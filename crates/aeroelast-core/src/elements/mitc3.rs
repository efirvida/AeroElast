// MITC3+ Shell Element Kernel
//
// High-performance implementation of the MITC3+ triangular shell element
// (Lee, Lee & Bathe, 2014).
//
// All geometry-constant quantities are precomputed once per element.
// No heap allocations in the hot path — fixed-size nalgebra matrices throughout.

use nalgebra::{DMatrix, Matrix2, Matrix3, SMatrix, SVector, Vector2, Vector3};

use crate::elements::corotational_utils::LocalFrame3;
use crate::materials::ShellConstitutive;

// ============================================================================
// Type aliases for fixed-size element matrices
// ============================================================================

/// 18×18 element stiffness/mass matrix (3 nodes × 6 DOFs)
pub type Mat18 = SMatrix<f64, 18, 18>;
/// 20×20 extended matrix (18 nodal + 2 bubble DOFs)
pub type Mat20 = SMatrix<f64, 20, 20>;
/// 18-element force/displacement vector
pub type Vec18 = SVector<f64, 18>;
/// 20-element extended vector
pub type Vec20 = SVector<f64, 20>;

// ============================================================================
// Gauss quadrature (Hammer points, degree 2 on triangle)
// ============================================================================
// N_GAUSS, GAUSS_R, GAUSS_S, GAUSS_W are the Hammer degree-2 triangle rule
// (points 1/6,2/3 mixed, weight 1/3 each); kept local here for zero-overhead
// reference in the hot path.

pub const N_GAUSS: usize = 3;

const GAUSS_R: [f64; N_GAUSS] = [1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0];
const GAUSS_S: [f64; N_GAUSS] = [1.0 / 6.0, 1.0 / 6.0, 2.0 / 3.0];
const GAUSS_W: [f64; N_GAUSS] = [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0];

// ============================================================================
// Tying points for MITC3+ assumed shear strain
// ============================================================================

const D_PARAM: f64 = 1.0e-4;

// Constant part: A, B, C
const TP_A: (f64, f64) = (1.0 / 6.0, 2.0 / 3.0);
const TP_B: (f64, f64) = (2.0 / 3.0, 1.0 / 6.0);
const TP_C: (f64, f64) = (1.0 / 6.0, 1.0 / 6.0);

// Linear part: D, E, F
const TP_D: (f64, f64) = (1.0 / 3.0 + D_PARAM, 1.0 / 3.0 - 2.0 * D_PARAM);
const TP_E: (f64, f64) = (1.0 / 3.0 - 2.0 * D_PARAM, 1.0 / 3.0 + D_PARAM);
const TP_F: (f64, f64) = (1.0 / 3.0 + D_PARAM, 1.0 / 3.0 + D_PARAM);

// ============================================================================
// Precomputed element data (geometry-constant, computed once in `new`)
// ============================================================================

/// All data that is constant for a given element geometry.
/// Computed once, reused for every assembly call.
#[derive(Clone)]
pub struct Mitc3Precomputed {
    /// Element area
    pub area: f64,
    /// Jacobian matrix (constant for linear triangle)
    pub j_mat: Matrix2<f64>,
    /// Jacobian inverse
    pub j_inv: Matrix2<f64>,
    /// Jacobian determinant
    pub det_j: f64,
    /// Shape function derivatives in Cartesian coords: dH[0,i] = dhi/dx, dH[1,i] = dhi/dy
    pub dh: Matrix2x3,
    /// Local coordinates (x1,y1, x2,y2, x3,y3)
    pub local_coords: [f64; 6],
    /// Transformation matrix local<->global (3×3 rotation part)
    pub t3: Matrix3<f64>,
    /// Covariant base vectors (constant for linear triangle)
    pub g_r: Vector2<f64>,
    pub g_s: Vector2<f64>,
    /// Constitutive matrices (material + thickness dependent, but constant per element)
    pub constitutive: ShellConstitutive,
    /// Drilling stiffness factor
    pub k_drill: f64,
    pub drilling_scale: f64,
    /// Thickness
    pub thickness: f64,
    /// Precomputed covariant shear at the 6 tying points (extended 20-DOF space)
    /// Each is (B_ert, B_est) as Vec20
    pub tying_ext_a: (Vec20, Vec20),
    pub tying_ext_b: (Vec20, Vec20),
    pub tying_ext_c: (Vec20, Vec20),
    pub tying_ext_d: (Vec20, Vec20),
    pub tying_ext_e: (Vec20, Vec20),
    pub tying_ext_f: (Vec20, Vec20),
}

/// 2×3 matrix type for shape function derivatives
type Matrix2x3 = SMatrix<f64, 2, 3>;

// ============================================================================
// Shape functions (pure, no state)
// ============================================================================

/// Linear shape functions: h1 = 1-r-s, h2 = r, h3 = s
#[inline(always)]
fn shape_functions(r: f64, s: f64) -> Vector3<f64> {
    Vector3::new(1.0 - r - s, r, s)
}

/// Bubble function: f4 = 27·r·s·(1-r-s)
#[inline(always)]
fn bubble(r: f64, s: f64) -> f64 {
    27.0 * r * s * (1.0 - r - s)
}

/// Bubble derivatives: (df4/dr, df4/ds)
#[inline(always)]
fn bubble_deriv(r: f64, s: f64) -> (f64, f64) {
    (
        27.0 * s * (1.0 - 2.0 * r - s),
        27.0 * r * (1.0 - r - 2.0 * s),
    )
}

/// Enriched shape functions: [f1, f2, f3, f4]
/// fi = hi - f4/3 for i=1,2,3
#[inline(always)]
fn enriched_shape(r: f64, s: f64) -> [f64; 4] {
    let h = shape_functions(r, s);
    let f4 = bubble(r, s);
    let f4_3 = f4 / 3.0;
    [h[0] - f4_3, h[1] - f4_3, h[2] - f4_3, f4]
}

/// Enriched shape function derivatives in natural coords
/// Returns (df/dr[4], df/ds[4])
#[inline(always)]
fn enriched_shape_deriv(r: f64, s: f64) -> ([f64; 4], [f64; 4]) {
    let (df4_dr, df4_ds) = bubble_deriv(r, s);
    let df4_dr_3 = df4_dr / 3.0;
    let df4_ds_3 = df4_ds / 3.0;
    (
        [-1.0 - df4_dr_3, 1.0 - df4_dr_3, -df4_dr_3, df4_dr],
        [-1.0 - df4_ds_3, -df4_ds_3, 1.0 - df4_ds_3, df4_ds],
    )
}

// ============================================================================
// Material frame rotation
// ============================================================================

/// Rotate the shell constitutive matrices from the global material reference
/// frame to the element local frame.
///
/// The global material reference direction is taken as global X = (1,0,0)
/// projected onto the shell plane. When the element's local e1 differs from
/// this reference (e.g. diagonal triangles formed by splitting quads), the
/// ABD matrices must be rotated to avoid a frame mismatch.
///
/// Rotation by angle β (angle of e1 from global X in the shell plane):
///   - cos_b = e1 · x_ref,  sin_b = e1 · y_ref  (y_ref = e3 × x_ref)
///   - Reuter T matrix (angle = -β): c = cos_b, s = -sin_b
///   - A/B/D_local = T(-β) · A/B/D_global · T(-β)^T
///   - Cs_local = R · Cs_global · R^T  (R is 2×2 in-plane rotation)
fn rotate_constitutive_to_local(
    constitutive: ShellConstitutive,
    e1: &Vector3<f64>,
    e3: &Vector3<f64>,
) -> ShellConstitutive {
    // Project global X onto the shell plane
    let x_global = Vector3::new(1.0, 0.0, 0.0);
    let x_proj = x_global - x_global.dot(e3) * e3;
    let x_ref_len = x_proj.norm();

    // If global X is nearly normal to shell, use global Z as reference instead
    let x_ref = if x_ref_len > 1e-10 {
        x_proj / x_ref_len
    } else {
        let z_global = Vector3::new(0.0, 0.0, 1.0);
        let z_proj = z_global - z_global.dot(e3) * e3;
        let z_len = z_proj.norm();
        if z_len > 1e-10 { z_proj / z_len } else { return constitutive; }
    };

    // cos and sin of angle β (angle of e1 from x_ref, measured in shell plane)
    let cos_b = e1.dot(&x_ref).clamp(-1.0, 1.0);
    let y_ref = e3.cross(&x_ref); // second in-plane reference direction
    let sin_b = e1.dot(&y_ref).clamp(-1.0, 1.0);

    // If already aligned (cos_b ≈ 1, sin_b ≈ 0), skip rotation
    if (cos_b - 1.0).abs() < 1e-12 {
        return constitutive;
    }

    // Reuter transformation T for rotation by (+β):
    // C_local = T(β) · C_global · T^T(β)
    // where β = angle of element e1 from global reference x_ref
    let c = cos_b;
    let s = sin_b;

    // T = [[c²,    s²,    2cs  ],
    //      [s²,    c²,   -2cs  ],
    //      [-cs,   cs,  c²-s² ]]
    let t = Matrix3::new(
        c * c,           s * s,           2.0 * c * s,
        s * s,           c * c,          -2.0 * c * s,
        -c * s,          c * s,           c * c - s * s,
    );

    // Rotate in-plane constitutive matrices: M_local = T · M_global · T^T
    let cm_rot           = t * constitutive.cm           * t.transpose();
    let cb_rot           = t * constitutive.cb           * t.transpose();
    let cb_coupling_rot  = t * constitutive.cb_coupling  * t.transpose();
    let cm_raw_rot       = t * constitutive.cm_raw       * t.transpose();

    // Rotate transverse shear (2×2): Cs_local = R · Cs_global · R^T
    // where R = [[cos_b, sin_b], [-sin_b, cos_b]] rotates (x_ref,y_ref) → (e1,e2)
    let r = Matrix2::new(cos_b, sin_b, -sin_b, cos_b);
    let cs_rot = r * constitutive.cs * r.transpose();

    ShellConstitutive {
        cm:          cm_rot,
        cb:          cb_rot,
        cb_coupling: cb_coupling_rot,
        cs:          cs_rot,
        cm_raw:      cm_raw_rot,
    }
}

// ============================================================================
// Precomputation
// ============================================================================

/// Drilling penalty over the in-plane shear stiffness of the section.
///
/// The triangle has no stiffness of its own about its normal, so any small positive value removes the
/// free rotation. On a curved surface the facets meet at an angle and the penalty also resists a part of
/// the bending rotation, so a large value makes coarse meshes too stiff.
const DRILL_FRACTION: f64 = 0.01;

impl Mitc3Precomputed {
    /// Create precomputed data for a MITC3+ element.
    ///
    /// `coords` is [x1,y1,z1, x2,y2,z2, x3,y3,z3] (9 values, row-major 3×3)
    /// `material_constitutive` is the precomputed constitutive matrices.
    /// `thickness` is the shell thickness.
    /// `shear_correction` is the shear correction factor (default 5/6).
    pub fn new(
        coords: &[f64; 9],
        constitutive: ShellConstitutive,
        thickness: f64,
        drilling_scale: f64,
    ) -> Self {
        let p1 = Vector3::new(coords[0], coords[1], coords[2]);
        let p2 = Vector3::new(coords[3], coords[4], coords[5]);
        let p3 = Vector3::new(coords[6], coords[7], coords[8]);

        // Local coordinate system
        let v12 = p2 - p1;
        let v13 = p3 - p1;
        let l12 = v12.norm();
        let e1 = v12 / l12;
        let n = v12.cross(&v13);
        let n_len = n.norm();
        let e3 = n / n_len;
        let e2 = e3.cross(&e1);

        // Rotation matrix (rows = local basis vectors)
        let t3 = Matrix3::new(
            e1[0], e1[1], e1[2], e2[0], e2[1], e2[2], e3[0], e3[1], e3[2],
        );

        // Local 2D coordinates
        let x1 = 0.0;
        let y1 = 0.0;
        let x2 = l12;
        let y2 = 0.0;
        let x3 = v13.dot(&e1);
        let y3 = v13.dot(&e2);
        let local_coords = [x1, y1, x2, y2, x3, y3];

        // Jacobian (constant for linear triangle)
        let dx_dr = x2 - x1;
        let dy_dr = y2 - y1;
        let dx_ds = x3 - x1;
        let dy_ds = y3 - y1;
        let j_mat = Matrix2::new(dx_dr, dy_dr, dx_ds, dy_ds);
        let det_j = dx_dr * dy_ds - dy_dr * dx_ds;
        let inv_det = 1.0 / det_j;
        let j_inv = Matrix2::new(
            dy_ds * inv_det,
            -dy_dr * inv_det,
            -dx_ds * inv_det,
            dx_dr * inv_det,
        );

        // Area = |detJ| / 2
        let area = det_j.abs() / 2.0;

        // Shape function derivatives in Cartesian (constant)
        // dh/dr = [-1, 1, 0], dh/ds = [-1, 0, 1]
        let dh_dr = Vector3::new(-1.0, 1.0, 0.0);
        let dh_ds = Vector3::new(-1.0, 0.0, 1.0);
        let dh_dx = j_inv[(0, 0)] * dh_dr + j_inv[(0, 1)] * dh_ds;
        let dh_dy = j_inv[(1, 0)] * dh_dr + j_inv[(1, 1)] * dh_ds;
        let dh = Matrix2x3::from_rows(&[dh_dx.transpose(), dh_dy.transpose()]);

        // Covariant base vectors (2D, in local plane)
        let g_r = Vector2::new(x2 - x1, y2 - y1);
        let g_s = Vector2::new(x3 - x1, y3 - y1);

        // Rotate constitutive matrices from the global material reference frame
        // (direction 1 = global X projected onto shell plane) to the element
        // local frame (direction 1 = e1).
        //
        // This is necessary because the laminate ABD matrices are computed with
        // a fixed global reference direction (global X), but the MITC3 element
        // computes strains in its own local frame (e1 = edge 0→1 direction).
        // For elements where e1 ≠ global-X (e.g., diagonal triangles from quad
        // splitting), the material must be rotated to avoid a frame mismatch.
        let constitutive = rotate_constitutive_to_local(constitutive, &e1, &e3);

        // Stiffness of the penalty on `(dv/dx - du/dy)/2 - theta_z` (Hughes & Brezzi 1989), per unit
        // area: a fraction of the in-plane shear stiffness `G h` of the section, so it has the same
        // units as the membrane stiffness and the result does not depend on the length unit.
        let k_drill = DRILL_FRACTION * constitutive.cm[(2, 2)] * drilling_scale;

        // Precompute tying point shear evaluations (extended space)
        let tying_ext_a =
            eval_covariant_shear_ext(TP_A.0, TP_A.1, &g_r, &g_s);
        let tying_ext_b =
            eval_covariant_shear_ext(TP_B.0, TP_B.1, &g_r, &g_s);
        let tying_ext_c =
            eval_covariant_shear_ext(TP_C.0, TP_C.1, &g_r, &g_s);
        let tying_ext_d =
            eval_covariant_shear_ext(TP_D.0, TP_D.1, &g_r, &g_s);
        let tying_ext_e =
            eval_covariant_shear_ext(TP_E.0, TP_E.1, &g_r, &g_s);
        let tying_ext_f =
            eval_covariant_shear_ext(TP_F.0, TP_F.1, &g_r, &g_s);

        Self {
            area,
            j_mat,
            j_inv,
            det_j,
            dh,
            local_coords,
            t3,
            g_r,
            g_s,
            constitutive,
            k_drill,
            drilling_scale,
            thickness,
            tying_ext_a,
            tying_ext_b,
            tying_ext_c,
            tying_ext_d,
            tying_ext_e,
            tying_ext_f,
        }
    }
}

// ============================================================================
// Covariant shear evaluation at a tying point (extended 20-DOF space)
// ============================================================================

/// Evaluate covariant transverse shear B-vectors (e_rt, e_st) at a parametric
/// point in the extended 20-DOF space (18 nodal + 2 bubble rotations).
///
/// Returns (B_ert, B_est) each as Vec20.
fn eval_covariant_shear_ext(
    r: f64,
    s: f64,
    g_r: &Vector2<f64>,
    g_s: &Vector2<f64>,
) -> (Vec20, Vec20) {
    let f = enriched_shape(r, s);

    let mut b_ert = Vec20::zeros();
    let mut b_est = Vec20::zeros();

    // Corner nodes
    for i in 0..3 {
        let w_idx = 6 * i + 2;
        let thx_idx = 6 * i + 3;
        let thy_idx = 6 * i + 4;

        // dh/dr = [-1, 1, 0], dh/ds = [-1, 0, 1]
        let dhi_dr = [-1.0, 1.0, 0.0][i];
        let dhi_ds = [-1.0, 0.0, 1.0][i];

        // w uses linear interpolation
        b_ert[w_idx] = dhi_dr;
        b_est[w_idx] = dhi_ds;

        // Rotation contribution: physical Reissner–Mindlin director.
        //
        // From Ko, Bathe & Zhang 2025 (MITC4/D), Eq. (3a), the offset
        // displacement interpolates as
        //     u(r,s,t) = Σ h_i u_i + (t/2) Σ a_i h_i (θ_i × V_in),
        // where θ is the physical rotation vector and V_in the shell director.
        // Linearizing the director about the flat reference gives
        //     V3 = e3 + θ × e3 = e3 + θy·e1 − θx·e2,
        // hence
        //     e_rt = dw/dr + V3·g_r = dw/dr + θy·g_r[0] − θx·g_r[1].
        // This is the Cartesian convention γ_xz = w_,x + θy and
        // γ_yz = w_,y − θx, the same one b_gamma_mitc4 uses.
        b_ert[thy_idx] = f[i] * g_r[0];
        b_ert[thx_idx] = -f[i] * g_r[1];

        b_est[thy_idx] = f[i] * g_s[0];
        b_est[thx_idx] = -f[i] * g_s[1];
    }

    // Bubble rotations (indices 18, 19)
    b_ert[19] = f[3] * g_r[0]; // thy4
    b_ert[18] = -f[3] * g_r[1]; // thx4

    b_est[19] = f[3] * g_s[0];
    b_est[18] = -f[3] * g_s[1];

    (b_ert, b_est)
}

// ============================================================================
// Extended bending B-matrix (3×20)
// ============================================================================

type Mat3x20 = SMatrix<f64, 3, 20>;

fn b_kappa_ext(r: f64, s: f64, j_inv: &Matrix2<f64>) -> Mat3x20 {
    let (df_dr, df_ds) = enriched_shape_deriv(r, s);

    // Convert to Cartesian
    let mut df_dx = [0.0; 4];
    let mut df_dy = [0.0; 4];
    for i in 0..4 {
        df_dx[i] = j_inv[(0, 0)] * df_dr[i] + j_inv[(0, 1)] * df_ds[i];
        df_dy[i] = j_inv[(1, 0)] * df_dr[i] + j_inv[(1, 1)] * df_ds[i];
    }

    let mut bk = Mat3x20::zeros();

    // Corner nodes
    for i in 0..3 {
        let thx = 6 * i + 3;
        let thy = 6 * i + 4;

        // κxx = ∂θy/∂x
        bk[(0, thy)] = df_dx[i];
        // κyy = -∂θx/∂y
        bk[(1, thx)] = -df_dy[i];
        // κxy = ∂θy/∂y - ∂θx/∂x
        bk[(2, thy)] = df_dy[i];
        bk[(2, thx)] = -df_dx[i];
    }

    // Bubble (indices 18=thx4, 19=thy4)
    bk[(0, 19)] = df_dx[3];
    bk[(1, 18)] = -df_dy[3];
    bk[(2, 19)] = df_dy[3];
    bk[(2, 18)] = -df_dx[3];

    bk
}

// ============================================================================
// Extended shear B-matrix (2×20) using precomputed tying point data
// ============================================================================

type Mat2x20 = SMatrix<f64, 2, 20>;

fn b_gamma_ext(
    r: f64,
    s: f64,
    pre: &Mitc3Precomputed,
) -> Mat2x20 {
    let (ref b_ert_a, ref b_est_a) = pre.tying_ext_a;
    let (ref b_ert_b, ref b_est_b) = pre.tying_ext_b;
    let (ref b_ert_c, ref b_est_c) = pre.tying_ext_c;
    let (ref b_ert_d, ref _b_est_d) = pre.tying_ext_d;
    let (ref _b_ert_e, ref b_est_e) = pre.tying_ext_e;
    let (ref b_ert_f, ref b_est_f) = pre.tying_ext_f;

    // Constant part (Eq. 15)
    let b_ert_const =
        (2.0 / 3.0) * (b_ert_b - 0.5 * b_est_b) + (1.0 / 3.0) * (b_ert_c + b_est_c);
    let b_est_const =
        (2.0 / 3.0) * (b_est_a - 0.5 * b_ert_a) + (1.0 / 3.0) * (b_ert_c + b_est_c);

    // Linear part (Eq. 16)
    let b_c_hat = (b_ert_f - b_ert_d) - (b_est_f - b_est_e);
    let b_ert_linear = (1.0 / 3.0) * &b_c_hat * (3.0 * s - 1.0);
    let b_est_linear = (1.0 / 3.0) * &b_c_hat * (1.0 - 3.0 * r);

    // Total assumed
    let b_ert = b_ert_const + b_ert_linear;
    let b_est = b_est_const + b_est_linear;

    // Transform covariant → Cartesian shear: γ = J^{-1} · e_cov
    // Derivation: e_cov = J · γ_cart (e_rt = g_r·γ, e_st = g_s·γ)
    // so γ_xz = J^{-1}[0,·]·e_cov,  γ_yz = J^{-1}[1,·]·e_cov
    let j_inv = &pre.j_inv;
    let b_xz = j_inv[(0, 0)] * &b_ert + j_inv[(0, 1)] * &b_est;
    let b_yz = j_inv[(1, 0)] * &b_ert + j_inv[(1, 1)] * &b_est;

    let mut bg = Mat2x20::zeros();
    for j in 0..20 {
        bg[(0, j)] = b_xz[j];
        bg[(1, j)] = b_yz[j];
    }
    bg
}

// ============================================================================
// Membrane B-matrix (3×18) — standard CST
// ============================================================================

pub type Mat3x18 = SMatrix<f64, 3, 18>;

/// The union DOF count of a strain-smoothed element: six nodes times six DOFs.
pub const SMOOTHED_UNION_DOFS: usize = 6 * SMOOTHED_UNION_NODES;

/// The membrane strain operator of a smoothed element, over the union layout.
pub type Mat3Union = SMatrix<f64, 3, { SMOOTHED_UNION_DOFS }>;

/// The element stiffness of a smoothed element, over the union layout.
pub type MatUnion = SMatrix<f64, { SMOOTHED_UNION_DOFS }, { SMOOTHED_UNION_DOFS }>;

fn b_membrane(dh: &Matrix2x3) -> Mat3x18 {
    let mut bm = Mat3x18::zeros();

    for i in 0..3 {
        let u_idx = 6 * i;
        let v_idx = 6 * i + 1;
        let dhi_dx = dh[(0, i)];
        let dhi_dy = dh[(1, i)];

        // εxx = ∂u/∂x
        bm[(0, u_idx)] = dhi_dx;
        // εyy = ∂v/∂y
        bm[(1, v_idx)] = dhi_dy;
        // γxy = ∂u/∂y + ∂v/∂x
        bm[(2, u_idx)] = dhi_dy;
        bm[(2, v_idx)] = dhi_dx;
    }

    bm
}

// ============================================================================
// Drilling B-matrix (row for θz only)
// ============================================================================

type RowVec18 = SMatrix<f64, 1, 18>;

/// Drilling B-row (1×18): gamma = (dv/dx - du/dy)/2 - theta_z.
/// The drilling strain of Hughes & Brezzi (1989), used here as a penalty.
fn b_drill(r: f64, s: f64, dh: &Matrix2x3) -> RowVec18 {
    let h = shape_functions(r, s);
    let mut bd = RowVec18::zeros();

    for i in 0..3 {
        let u_idx = 6 * i;
        let v_idx = 6 * i + 1;
        let thz_idx = 6 * i + 5;
        let dhi_dx = dh[(0, i)];
        let dhi_dy = dh[(1, i)];

        // (∂v/∂x - ∂u/∂y)/2 - θz
        bd[(0, u_idx)] = -0.5 * dhi_dy;
        bd[(0, v_idx)] = 0.5 * dhi_dx;
        bd[(0, thz_idx)] = -h[i];
    }

    bd
}

// ============================================================================
// Stiffness matrix computation
// ============================================================================

/// Compute the 18×18 element stiffness matrix in LOCAL coordinates.
///
/// This computes K = K_membrane + K_bending_shear_condensed + K_coupling.
/// The bending-shear part uses the MITC3+ bubble enrichment and is statically
/// condensed from a 20-DOF to 18-DOF space.
pub fn compute_ke_local(pre: &Mitc3Precomputed) -> Mat18 {
    let bm = b_membrane(&pre.dh);
    compute_ke_local_with_membrane(pre, &[bm; N_GAUSS])
}

/// Compute the 18×18 element stiffness in LOCAL coordinates using a prescribed
/// membrane strain operator at each Gauss point.
///
/// `bm_gp[gp]` is the local Cartesian membrane B matrix used at Gauss point
/// `gp`.  Passing the element's own `b_membrane` at all three points reproduces
/// [`compute_ke_local`] exactly, which is what keeps the MITC3+ of Lee, Lee &
/// Bathe 2014 available.  Passing the strain-smoothed operators built by
/// [`smoothed_membrane_b`] gives the strain-smoothed MITC3+ of Lee & Lee 2019.
///
/// Only the membrane field is parameterised.  The bending and transverse shear
/// fields below are the MITC3+ ones either way, which is what the 2019 paper
/// prescribes: *"We use the originally defined b1 eij and b2 eij for the
/// covariant bending strains. For the covariant transverse shear strains, we
/// adopt the assumed strains of the MITC3+ shell element."*
pub fn compute_ke_local_with_membrane(pre: &Mitc3Precomputed, bm_gp: &[Mat3x18; N_GAUSS]) -> Mat18 {
    let area = pre.area;
    let cm = &pre.constitutive.cm;
    let cb = &pre.constitutive.cb;
    let cb_coupling = &pre.constitutive.cb_coupling;
    let cs = &pre.constitutive.cs;
    let dh = &pre.dh;
    let j_inv = &pre.j_inv;

    // --- Drilling stiffness ---
    let mut k_drill_total = Mat18::zeros();
    for gp in 0..N_GAUSS {
        let bd = b_drill(GAUSS_R[gp], GAUSS_S[gp], dh);
        k_drill_total += (GAUSS_W[gp] * area * pre.k_drill) * (bd.transpose() * &bd);
    }

    // --- Membrane, bending, shear and B-coupling over the Gauss points ---
    //
    // The membrane term is accumulated inside this loop rather than before it,
    // because a smoothed membrane operator differs from Gauss point to Gauss
    // point.  The weights sum to one, so a constant operator reproduces the
    // previous `area * bm^T cm bm` exactly.
    let mut km = Mat18::zeros();
    let mut k_ext = Mat20::zeros();
    // B-coupling: bm^T · B · bk_ext  (18×20) — full extended space
    let mut k_mb_ext = SMatrix::<f64, 18, 20>::zeros();
    for gp in 0..N_GAUSS {
        let r = GAUSS_R[gp];
        let s = GAUSS_S[gp];
        let w = GAUSS_W[gp];
        let bm = &bm_gp[gp];

        let bk = b_kappa_ext(r, s, j_inv);
        let bg = b_gamma_ext(r, s, pre);

        km += (w * area) * (bm.transpose() * cm * bm);
        k_ext += w * area * (bk.transpose() * cb * &bk + bg.transpose() * cs * &bg);

        // Membrane-bending coupling
        k_mb_ext += (w * area) * (bm.transpose() * cb_coupling * &bk);
    }

    // Extract nodal and bubble blocks
    let k_uu = k_ext.fixed_view::<18, 18>(0, 0).into_owned();
    let k_uq = k_ext.fixed_view::<18, 2>(0, 18).into_owned();
    let k_qu = k_ext.fixed_view::<2, 18>(18, 0).into_owned();
    let k_qq = k_ext.fixed_view::<2, 2>(18, 18).into_owned();

    // B-coupling blocks
    let k_mb_uu: SMatrix<f64, 18, 18> = k_mb_ext.fixed_view::<18, 18>(0, 0).into_owned();
    let k_mb_uq: SMatrix<f64, 18, 2>  = k_mb_ext.fixed_view::<18, 2>(0, 18).into_owned();

    // 2×2 inverse (explicit for performance)
    let det_qq = k_qq[(0, 0)] * k_qq[(1, 1)] - k_qq[(0, 1)] * k_qq[(1, 0)];
    let inv_qq = SMatrix::<f64, 2, 2>::new(
        k_qq[(1, 1)] / det_qq,
        -k_qq[(0, 1)] / det_qq,
        -k_qq[(1, 0)] / det_qq,
        k_qq[(0, 0)] / det_qq,
    );

    // Modified [uq] block: include B-coupling to bubble DOFs
    let k_uq_full = k_uq + &k_mb_uq;
    let k_qu_full = k_qu + k_mb_uq.transpose();

    // Condensed bending+shear+B-coupling stiffness
    let k_mb_sym = &k_mb_uu + k_mb_uu.transpose();
    let k_bs_cond = k_uu + k_mb_sym - &k_uq_full * &inv_qq * &k_qu_full;

    // Total local stiffness
    let k_local = km + k_drill_total + k_bs_cond;

    // Symmetrize
    0.5 * (&k_local + k_local.transpose())
}

/// The element stiffness over the union DOF layout of a strain-smoothed element.
///
/// Rows and columns `0..18` are the target's own DOFs; `18..36` are the unique
/// node of each of the three edge neighbours, in edge order.  The bending,
/// transverse shear and drilling terms act only on the target's own DOFs - the
/// 2019 paper keeps them as they are - while the membrane and the
/// membrane-bending coupling use the supplied union membrane operators, which is
/// what couples the target to its neighbours.
///
/// The result is in the union's **local** DOF space; rotate it with
/// [`transform_union_to_global`] before assembling.  With a membrane operator
/// whose first 18 columns are the element's own `b_membrane` and whose remaining
/// columns are zero, the top-left 18x18 block reproduces [`compute_ke_local`]
/// exactly.  That is the property the unit tests pin down - for an isotropic
/// material and again with the membrane-bending coupling switched on, because
/// the isotropic case alone cannot see the coupling - and it is what makes this a
/// strict extension of the MITC3+ of Lee, Lee & Bathe 2014 rather than a
/// replacement.
///
/// **Validation (issue #2, resolved).** With the relative-frame convective
/// transform of Eq. (15), the union rotation and the shared-node displacement
/// rotation in place, the smoothed element reproduces Lee & Lee 2019
/// (CAS 223:106096, Table 6, Mesh I) on the Scordelis-Lo roof: 0.9924 at N=8
/// against 1.0323 and 0.9974 at N=16 against 1.0075, both inside 5%, and it
/// removes the membrane locking that holds the un-smoothed MITC3+ at
/// 0.8561 / 0.9545.  `_aeroelast.assemble_smoothed_mitc3` assembles it end to
/// end and `tests/test_mitc3_smoothed.py` pins the two cells.
pub fn compute_ke_union_smoothed(pre: &Mitc3Precomputed, bm_union: &[Mat3Union; N_GAUSS]) -> MatUnion {
    const U: usize = SMOOTHED_UNION_DOFS;
    let area = pre.area;
    let cm = &pre.constitutive.cm;
    let cb = &pre.constitutive.cb;
    let cb_coupling = &pre.constitutive.cb_coupling;
    let cs = &pre.constitutive.cs;
    let dh = &pre.dh;
    let j_inv = &pre.j_inv;

    // --- Drilling stiffness: the target's own DOFs only ---
    let mut k_drill = Mat18::zeros();
    for gp in 0..N_GAUSS {
        let bd = b_drill(GAUSS_R[gp], GAUSS_S[gp], dh);
        k_drill += (GAUSS_W[gp] * area * pre.k_drill) * (bd.transpose() * &bd);
    }
    let mut k_drill_union = MatUnion::zeros();
    k_drill_union
        .fixed_view_mut::<18, 18>(0, 0)
        .copy_from(&k_drill);

    // --- Membrane and coupling over the union; bending and shear on the element ---
    let mut km = MatUnion::zeros();
    let mut k_ext = Mat20::zeros();
    let mut k_mb_ext = SMatrix::<f64, U, 20>::zeros();
    for gp in 0..N_GAUSS {
        let r = GAUSS_R[gp];
        let s = GAUSS_S[gp];
        let w = GAUSS_W[gp];
        let bm = &bm_union[gp];

        let bk = b_kappa_ext(r, s, j_inv);
        let bg = b_gamma_ext(r, s, pre);

        km += (w * area) * (bm.transpose() * cm * bm);
        k_ext += w * area * (bk.transpose() * cb * &bk + bg.transpose() * cs * &bg);
        k_mb_ext += (w * area) * (bm.transpose() * cb_coupling * &bk);
    }

    // The element-only bending and shear block lives in the target's own DOFs.
    let mut k_uu = MatUnion::zeros();
    k_uu.fixed_view_mut::<18, 18>(0, 0)
        .copy_from(&k_ext.fixed_view::<18, 18>(0, 0));
    let k_uq = k_ext.fixed_view::<18, 2>(0, 18).into_owned();
    let k_qq = k_ext.fixed_view::<2, 2>(18, 18).into_owned();

    let k_mb_uu: SMatrix<f64, U, 18> = k_mb_ext.fixed_view::<U, 18>(0, 0).into_owned();
    let k_mb_uq: SMatrix<f64, U, 2> = k_mb_ext.fixed_view::<U, 2>(0, 18).into_owned();

    // 2x2 inverse of the bubble block (explicit, as in the un-smoothed path).
    let det_qq = k_qq[(0, 0)] * k_qq[(1, 1)] - k_qq[(0, 1)] * k_qq[(1, 0)];
    let inv_qq = SMatrix::<f64, 2, 2>::new(
        k_qq[(1, 1)] / det_qq,
        -k_qq[(0, 1)] / det_qq,
        -k_qq[(1, 0)] / det_qq,
        k_qq[(0, 0)] / det_qq,
    );

    // The target's own u-q block, then the coupling's.
    let mut k_uq_union = SMatrix::<f64, U, 2>::zeros();
    k_uq_union.fixed_view_mut::<18, 2>(0, 0).copy_from(&k_uq);
    let k_uq_full = k_uq_union + &k_mb_uq;
    let k_qu_full = k_uq_full.transpose();

    // The coupling's u-u contribution.  In the element's own space it is
    // `k_mb_uu + k_mb_uu^T`, the two cross terms of the coupling's virtual work.
    // In the union space those two terms are transposes of each other and land in
    // different sub-blocks of the same 36x36 matrix: the first spans all union
    // rows against the target's own columns, the second the target's own rows
    // against all union columns.
    let mut coupling_rows = MatUnion::zeros();
    coupling_rows
        .fixed_view_mut::<U, 18>(0, 0)
        .copy_from(&k_mb_uu);
    let mut coupling_columns = MatUnion::zeros();
    coupling_columns
        .fixed_view_mut::<18, U>(0, 0)
        .copy_from(&k_mb_uu.transpose());
    let k_mb_sym = coupling_rows + coupling_columns;

    let k_bs_cond = k_uu + k_mb_sym - &k_uq_full * &inv_qq * &k_qu_full;
    let k_total = km + k_drill_union + k_bs_cond;

    0.5 * (&k_total + k_total.transpose())
}


// The strain-smoothed element is linear only: there is no internal force and no tangent over the union layout.
// The 2019 paper presents the smoothed element for nonlinear analysis too, but how the smoothing interacts with the
// geometric (Green-Lagrange) terms has not been extracted from it, so that path is not implemented.

/// The union's local-to-global rotation: the target's frame for its own nodes
/// (slots 0..2) and each neighbour's own frame for its unique node (slot 3 + k).
///
/// This is what makes the union assembly frame-consistent.  The smoothed
/// operator maps each element's own local DOFs, so the finished stiffness must be
/// rotated block by block with the frame of the element that owns each slot -
/// using the target's frame for all six slots would be wrong for the neighbours.
///
/// `frames[slot]` is the owning element's `t3`; a padded boundary slot never
/// carries weight, so its frame is irrelevant.
pub fn union_rotation(frames: &[Matrix3<f64>; SMOOTHED_UNION_NODES]) -> MatUnion {
    let mut t = MatUnion::zeros();
    for (slot, frame) in frames.iter().enumerate() {
        let base = 6 * slot;
        for a in 0..3 {
            for b in 0..3 {
                // Both the translational and the rotational 3x3 slots carry the
                // same frame.  Leaving the rotational block zero (issue #2) made
                // T singular and annihilated every rotational DOF in
                // `transform_union_to_global` = T^T K T.
                t[(base + a, base + b)] = frame[(a, b)];
                t[(base + 3 + a, base + 3 + b)] = frame[(a, b)];
            }
        }
    }
    t
}

/// Rotate a union stiffness from the union's local DOFs to global ones.
pub fn transform_union_to_global(
    k_local: &MatUnion,
    frames: &[Matrix3<f64>; SMOOTHED_UNION_NODES],
) -> MatUnion {
    let t = union_rotation(frames);
    t.transpose() * k_local * t
}

/// Compute the 18×18 element stiffness in GLOBAL coordinates.
pub fn compute_ke_global(pre: &Mitc3Precomputed) -> Mat18 {
    let k_local = compute_ke_local(pre);
    transform_to_global(&k_local, &pre.t3)
}

/// Number of nodes in the union layout a smoothed element spans: the target's
/// three nodes plus the unique node of each of its three edge neighbours.
pub const SMOOTHED_UNION_NODES: usize = 6;

/// The strain-smoothed membrane strain operators of a target triangle, one per
/// Gauss point, expressed over the union DOF layout.
///
/// Reference: Lee, C., Lee, P.-S., "The strain-smoothed MITC3+ shell finite
/// element", *Computers and Structures* 223:106096, 2019.  The weights come from
/// [`crate::elements::smoothing::smoothed_membrane_strain`], which also holds
/// the derivation: Eq. (15) carries each neighbour's covariant strain into the
/// target's convected coordinates, Eqs. (16) and (17) average it with the target
/// weighted by projected area, the boundary rule falls back to the target's own
/// strain when an edge has no neighbour, and Eq. (18) assigns the three pairwise
/// strains to the three Gauss points cyclically.
///
/// `entries[0]` is the target and `entries[1 + k]` is the element across local
/// edge `k`; `slots[entry][local_node]` is the union slot (0..6) that the
/// entry's local node occupies.  A `None` entry contributes nothing because the
/// boundary rule has already folded its weight onto the target.
///
/// The returned matrices act on the union's **local** DOF components - the
/// target's own for its nodes, each neighbour's own for its unique node - and
/// produce the target's local Cartesian membrane strain.  The finished stiffness
/// is rotated to global by [`transform_union_to_global`], which uses each
/// element's own frame, so no frame is mixed anywhere inside the operator.
pub fn smoothed_membrane_b(
    target: &Mitc3Precomputed,
    entries: &[Option<&Mitc3Precomputed>; 4],
    slots: &[[usize; 3]; 4],
    weights: &[[Matrix3<f64>; 4]; N_GAUSS],
) -> [Mat3Union; N_GAUSS] {
    // The union's local DOFs use the target's frame for its own three slots and
    // each neighbour's own frame for its unique node (see [`union_rotation`]).
    // A shared node therefore carries target-local components when a neighbour's
    // membrane operator reads it, so the operator must rotate it into the
    // neighbour's frame first: `Q = t3_entry · t3_owner(slot)^T`.  Applying the
    // neighbour's covariant transform twice, or skipping this displacement
    // rotation, is what made the curved-shell result wrong (issue #2).
    let mut slot_frame = [target.t3; SMOOTHED_UNION_NODES];
    for edge in 0..3 {
        if let Some(pre) = entries[1 + edge] {
            slot_frame[3 + edge] = pre.t3;
        }
    }

    // Each entry's covariant membrane operator `J_e · b_e` in its own local
    // DOFs, with the translational columns rotated from the union's owner-local
    // components into that entry's frame.  The `weights` already carry Eq. (15),
    // so no covariant transform is applied here.
    let mut covariant: [Option<SMatrix<f64, 3, 18>>; 4] = [None, None, None, None];
    for entry in 0..4 {
        let Some(pre) = entries[entry] else {
            continue;
        };
        let raw = crate::elements::smoothing::tensor_operator(&pre.j_mat) * b_membrane(&pre.dh);
        let mut effective = SMatrix::<f64, 3, 18>::zeros();
        for local_node in 0..3 {
            let q = pre.t3 * slot_frame[slots[entry][local_node]].transpose();
            let column = 6 * local_node;
            for dof in 0..3 {
                for row in 0..3 {
                    let mut acc = 0.0;
                    for k in 0..3 {
                        acc += raw[(row, column + k)] * q[(k, dof)];
                    }
                    effective[(row, column + dof)] = acc;
                }
            }
        }
        covariant[entry] = Some(effective);
    }

    // Back to the target's local Cartesian frame.  A singular target Jacobian is
    // degenerate geometry; the identity keeps the operator finite rather than
    // producing NaN.
    let back = crate::elements::smoothing::tensor_operator(
        &target.j_mat.try_inverse().unwrap_or_else(Matrix2::identity),
    );

    let mut out = [Mat3Union::zeros(); N_GAUSS];
    for gp in 0..N_GAUSS {
        let mut cov = Mat3Union::zeros();
        for entry in 0..4 {
            let Some(b_entry) = &covariant[entry] else {
                continue;
            };
            let w = &weights[gp][entry];
            if w.norm() < f64::MIN_POSITIVE {
                continue;
            }
            for local_node in 0..3 {
                let column = 6 * local_node;
                let target_column = 6 * slots[entry][local_node];
                for dof in 0..6 {
                    for row in 0..3 {
                        cov[(row, target_column + dof)] += w[(row, 0)] * b_entry[(0, column + dof)]
                            + w[(row, 1)] * b_entry[(1, column + dof)]
                            + w[(row, 2)] * b_entry[(2, column + dof)];
                    }
                }
            }
        }
        out[gp] = back * cov;
    }
    out
}

// ============================================================================
// Mass matrix computation
// ============================================================================

/// Compute the 18×18 consistent mass matrix in GLOBAL coordinates.
pub fn compute_me_global(pre: &Mitc3Precomputed, rho: f64) -> Mat18 {
    let area = pre.area;
    let h = pre.thickness;
    let m_trans = rho * h;
    let m_rot = rho * h * h * h / 12.0;

    let mut m_local = Mat18::zeros();

    for gp in 0..N_GAUSS {
        let hf = shape_functions(GAUSS_R[gp], GAUSS_S[gp]);
        let w = GAUSS_W[gp];

        for i in 0..3 {
            for j in 0..3 {
                let val_t = hf[i] * hf[j] * m_trans * w * area;
                let val_r = hf[i] * hf[j] * m_rot * w * area;

                for k in 0..3 {
                    m_local[(6 * i + k, 6 * j + k)] += val_t;
                }
                for k in 3..6 {
                    m_local[(6 * i + k, 6 * j + k)] += val_r;
                }
            }
        }
    }

    transform_to_global(&m_local, &pre.t3)
}

/// Compute the 18×18 consistent mass matrix for composite elements (global coords).
///
/// Uses pre-computed ply-integrated mass parameters instead of ρ·h.
pub fn compute_me_composite_global(
    pre: &Mitc3Precomputed,
    mass_per_area: f64,
    rotational_inertia: f64,
) -> Mat18 {
    let area = pre.area;
    let m_trans = mass_per_area;
    let m_rot = rotational_inertia;

    let mut m_local = Mat18::zeros();

    for gp in 0..N_GAUSS {
        let hf = shape_functions(GAUSS_R[gp], GAUSS_S[gp]);
        let w = GAUSS_W[gp];

        for i in 0..3 {
            for j in 0..3 {
                let val_t = hf[i] * hf[j] * m_trans * w * area;
                let val_r = hf[i] * hf[j] * m_rot * w * area;

                for k in 0..3 {
                    m_local[(6 * i + k, 6 * j + k)] += val_t;
                }
                for k in 3..6 {
                    m_local[(6 * i + k, 6 * j + k)] += val_r;
                }
            }
        }
    }

    transform_to_global(&m_local, &pre.t3)
}

// ============================================================================
// Transformation local <-> global
// ============================================================================

/// Transform an 18×18 matrix from local to global: T^T · K · T
fn transform_to_global(k_local: &Mat18, t3: &Matrix3<f64>) -> Mat18 {
    let t = t18(t3);
    t.transpose() * k_local * &t
}

/// The 18×18 block-diagonal rotation taking an element's global DOF components to
/// its local ones.  `t3`'s rows are the element's local basis vectors, so a
/// global vector's local components are `t3 * global`.
fn t18(t3: &Matrix3<f64>) -> Mat18 {
    let mut out = Mat18::zeros();
    for block in 0..6 {
        let row = 3 * block;
        for a in 0..3 {
            for b in 0..3 {
                out[(row + a, row + b)] = t3[(a, b)];
            }
        }
    }
    out
}

/// Update corotational local frame from deformed MITC3 node coordinates.
pub fn update_corotational_frame_mitc3(coords_def: &[[f64; 3]; 3]) -> LocalFrame3 {
    let p0 = Vector3::new(coords_def[0][0], coords_def[0][1], coords_def[0][2]);
    let p1 = Vector3::new(coords_def[1][0], coords_def[1][1], coords_def[1][2]);
    let p2 = Vector3::new(coords_def[2][0], coords_def[2][1], coords_def[2][2]);

    let v01 = p1 - p0;
    let v02 = p2 - p0;

    let e1 = if v01.norm() > 1e-12 {
        v01.normalize()
    } else {
        Vector3::new(1.0, 0.0, 0.0)
    };

    let n = e1.cross(&v02);
    let e3 = if n.norm() > 1e-12 {
        n.normalize()
    } else {
        Vector3::new(0.0, 0.0, 1.0)
    };

    let e2_raw = e3.cross(&e1);
    let e2 = if e2_raw.norm() > 1e-12 {
        e2_raw.normalize()
    } else {
        Vector3::new(0.0, 1.0, 0.0)
    };

    LocalFrame3 { e1, e2, e3 }
}

/// Build 18×18 global-to-local transformation matrix from deformed frame.
///
/// Block-diagonal with 6 repeated 3×3 rotation blocks (3 translational + 3 rotational
/// triplets over 3 nodes total).
pub fn build_t18_deformed(frame: &LocalFrame3) -> DMatrix<f64> {
    let r_elem = Matrix3::new(
        frame.e1[0], frame.e1[1], frame.e1[2],
        frame.e2[0], frame.e2[1], frame.e2[2],
        frame.e3[0], frame.e3[1], frame.e3[2],
    );

    let mut t18 = DMatrix::<f64>::zeros(18, 18);
    for i in 0..6 {
        let r = 3 * i;
        for a in 0..3 {
            for b in 0..3 {
                t18[(r + a, r + b)] = r_elem[(a, b)];
            }
        }
    }
    t18
}

// ============================================================================
// Nonlinear: Displacement gradient, Green-Lagrange strain
// ============================================================================
// Total-Lagrangian formulation in the element's Cartesian axes. Jeon, Lee, Lee & Bathe
// (2015), C&S 146:91-104, is the MITC3+ nonlinear paper; this path was derived from the
// linear element (see "Kinematics" below) and has not been compared with it term by term.

/// Compute displacement gradient H = ∂u/∂X at centroid.
///
/// `u_local` is the 18-DOF displacement in local coordinates.
/// Returns 3×3 H matrix (only first 2 columns are non-zero for flat shell).
pub fn displacement_gradient(pre: &Mitc3Precomputed, u_local: &Vec18) -> Matrix3<f64> {
    let dh = &pre.dh;
    let mut h_mat = Matrix3::zeros();

    for i in 0..3 {
        let ux = u_local[6 * i];
        let uy = u_local[6 * i + 1];
        let uz = u_local[6 * i + 2];
        let dhi_dx = dh[(0, i)];
        let dhi_dy = dh[(1, i)];

        // H[comp, deriv_dir]
        h_mat[(0, 0)] += ux * dhi_dx;
        h_mat[(0, 1)] += ux * dhi_dy;
        h_mat[(1, 0)] += uy * dhi_dx;
        h_mat[(1, 1)] += uy * dhi_dy;
        h_mat[(2, 0)] += uz * dhi_dx;
        h_mat[(2, 1)] += uz * dhi_dy;
    }

    h_mat
}

/// Compute Green-Lagrange strain tensor: E = 0.5·(H + H^T + H^T·H)
pub fn green_lagrange_strain(h_mat: &Matrix3<f64>) -> Matrix3<f64> {
    0.5 * (h_mat + h_mat.transpose() + h_mat.transpose() * h_mat)
}

/// Green-Lagrange strain in membrane Voigt form: [Exx, Eyy, 2·Exy]
pub fn gl_strain_voigt(h_mat: &Matrix3<f64>) -> Vector3<f64> {
    let e = green_lagrange_strain(h_mat);
    Vector3::new(e[(0, 0)], e[(1, 1)], 2.0 * e[(0, 1)])
}

// ============================================================================
// Nonlinear: B_L, B_NL, B_geometric matrices
// ============================================================================

type Mat6x18 = SMatrix<f64, 6, 18>;

/// Linear strain-displacement matrix B_L (6×18) for TL formulation.
pub fn compute_b_l(dh: &Matrix2x3) -> Mat3x18 {
    // For membrane only (rows: εxx, εyy, γxy)
    b_membrane(dh)
}

/// Nonlinear strain-displacement matrix B_NL (3×18) depending on current displacement.
pub fn compute_b_nl(dh: &Matrix2x3, h_mat: &Matrix3<f64>) -> Mat3x18 {
    let mut b_nl = Mat3x18::zeros();

    for i in 0..3 {
        let col = 6 * i;
        let dni_dx = dh[(0, i)];
        let dni_dy = dh[(1, i)];

        // Exx nonlinear: (∂u/∂x)·δ(∂u/∂x) + (∂v/∂x)·δ(∂v/∂x) + (∂w/∂x)·δ(∂w/∂x)
        b_nl[(0, col)] = h_mat[(0, 0)] * dni_dx;
        b_nl[(0, col + 1)] = h_mat[(1, 0)] * dni_dx;
        b_nl[(0, col + 2)] = h_mat[(2, 0)] * dni_dx;

        // Eyy nonlinear
        b_nl[(1, col)] = h_mat[(0, 1)] * dni_dy;
        b_nl[(1, col + 1)] = h_mat[(1, 1)] * dni_dy;
        b_nl[(1, col + 2)] = h_mat[(2, 1)] * dni_dy;

        // 2*Exy nonlinear
        b_nl[(2, col)] = h_mat[(0, 0)] * dni_dy + h_mat[(0, 1)] * dni_dx;
        b_nl[(2, col + 1)] = h_mat[(1, 0)] * dni_dy + h_mat[(1, 1)] * dni_dx;
        b_nl[(2, col + 2)] = h_mat[(2, 0)] * dni_dy + h_mat[(2, 1)] * dni_dx;
    }

    b_nl
}

/// Geometric B-matrix (6×18) for K_σ computation.
pub fn compute_b_geometric(dh: &Matrix2x3) -> Mat6x18 {
    let mut bg = Mat6x18::zeros();

    for i in 0..3 {
        let col = 6 * i;
        let dni_dx = dh[(0, i)];
        let dni_dy = dh[(1, i)];

        bg[(0, col)] = dni_dx; // ∂u/∂x
        bg[(1, col)] = dni_dy; // ∂u/∂y
        bg[(2, col + 1)] = dni_dx; // ∂v/∂x
        bg[(3, col + 1)] = dni_dy; // ∂v/∂y
        bg[(4, col + 2)] = dni_dx; // ∂w/∂x
        bg[(5, col + 2)] = dni_dy; // ∂w/∂y
    }

    bg
}

// ============================================================================
// Nonlinear: Geometric stiffness K_σ
// ============================================================================

type Mat6 = SMatrix<f64, 6, 6>;

/// Compute geometric stiffness K_σ (18×18) in local coordinates.
///
/// `sigma_membrane` = [σxx, σyy, σxy]
pub fn compute_k_sigma_local(
    pre: &Mitc3Precomputed,
    sigma_membrane: &Vector3<f64>,
) -> Mat18 {
    let h = pre.thickness;

    // 2×2 stress block
    let s_m = Matrix2::new(
        sigma_membrane[0] * h,
        sigma_membrane[2] * h,
        sigma_membrane[2] * h,
        sigma_membrane[1] * h,
    );

    // 6×6 block diagonal
    let mut s_tilde = Mat6::zeros();
    s_tilde.fixed_view_mut::<2, 2>(0, 0).copy_from(&s_m);
    s_tilde.fixed_view_mut::<2, 2>(2, 2).copy_from(&s_m);
    s_tilde.fixed_view_mut::<2, 2>(4, 4).copy_from(&s_m);

    // For CST, B_G is constant → K_σ = area * B_G^T S̃ B_G
    let bg = compute_b_geometric(&pre.dh);
    let k_sigma = pre.area * (bg.transpose() * &s_tilde * &bg);

    0.5 * (&k_sigma + k_sigma.transpose())
}

// ============================================================================
// Nonlinear: Tangent stiffness K_T
// ============================================================================

/// Compute tangent stiffness K_T (18×18) in GLOBAL coordinates.
///
/// It is the exact derivative of [`compute_fint_global`]`(.., true)`: the Hessian of the
/// strain energy `1/2 e^T W e` of [`NonlinearStrain`], so it is symmetric at every state.
/// `K_T(0)` equals [`compute_ke_global`] to round-off.
///
/// `u_global` is the 18-DOF displacement vector in global coordinates; its rotations are
/// total rotation vectors.
pub fn compute_kt_global(pre: &Mitc3Precomputed, u_global: &Vec18) -> Mat18 {
    let u_local = global_to_local_disp(u_global, &pre.t3);
    let strain = NonlinearStrain::new(pre, &u_local);
    let w = section_stiffness(pre);
    let k_local =
        strain.b.transpose() * w * strain.b + strain.geometric_stiffness(pre, &(w * strain.e));
    transform_to_global(&(0.5 * (k_local + k_local.transpose())), &pre.t3)
}

/// Compute first-order corotational tangent stiffness for MITC3 in global coordinates.
///
/// Formulation: K_T^coro = T_def^T · K_L(local frame) · T_def,
/// where K_L is evaluated as the linearized local tangent at zero corotated
/// displacement (same phase strategy used by MITC4).
pub fn compute_kt_corotational(pre: &Mitc3Precomputed, u_global: &[f64]) -> DMatrix<f64> {
    assert_eq!(u_global.len(), 18, "MITC3 requires 18 DOFs");

    let mut coords_def = [[0.0_f64; 3], [0.0_f64; 3], [0.0_f64; 3]];

    // Rebuild from true initial 3D geometry using inverse local-to-global map from pre.t3.
    // pre.local_coords are element-local, so use original reference coords extracted from t3
    // path via local basis: x_global = t3^T * x_local.
    let t3t = pre.t3.transpose();
    for i in 0..3 {
        let x_local = Vector3::new(pre.local_coords[2 * i], pre.local_coords[2 * i + 1], 0.0);
        let x_global = t3t * x_local;
        coords_def[i][0] = x_global[0] + u_global[6 * i];
        coords_def[i][1] = x_global[1] + u_global[6 * i + 1];
        coords_def[i][2] = x_global[2] + u_global[6 * i + 2];
    }

    let frame = update_corotational_frame_mitc3(&coords_def);
    let t_def = build_t18_deformed(&frame);

    let k_local = compute_kt_local(pre, &Vec18::zeros());
    let k_local_dyn = DMatrix::from_column_slice(18, 18, k_local.as_slice());
    let k_coro = t_def.transpose() * k_local_dyn * t_def;

    0.5 * (&k_coro + k_coro.transpose())
}

fn compute_kt_local(pre: &Mitc3Precomputed, u_local: &Vec18) -> Mat18 {
    let k0 = compute_ke_local(pre);
    let h_mat = displacement_gradient(pre, u_local);
    let eps_gl = gl_strain_voigt(&h_mat);
    let sigma_m = &pre.constitutive.cm_raw * &eps_gl;
    let k_sigma = compute_k_sigma_local(pre, &sigma_m);

    let dh = &pre.dh;
    let b_l = compute_b_l(dh);
    let b_nl = compute_b_nl(dh, &h_mat);
    let cm_raw = &pre.constitutive.cm_raw;
    let area = pre.area;
    let h = pre.thickness;

    let k_l = area
        * h
        * (b_l.transpose() * cm_raw * &b_nl
            + b_nl.transpose() * cm_raw * &b_l
            + b_nl.transpose() * cm_raw * &b_nl);

    let k_t_local = k0 + k_l + k_sigma;
    0.5 * (&k_t_local + k_t_local.transpose())
}

// ============================================================================
// Nonlinear: Internal forces
// ============================================================================

// Kinematics. The local reference axes are `E1, E2, E3` and `F_x, F_y` are the columns of the
// deformation gradient of the mid-surface, constant over the element. Each node carries the
// triad `R(theta_i) E_a`, with `theta_i` the TOTAL rotation vector (the convention of the
// quadrilateral and of the solvers). The generalised strains are
//
//   E     = Green-Lagrange membrane strain                                (3, constant)
//   psi_i = [F_x . d_i, F_y . d_i],   d_i = R(theta_i) E3                 (2 per node)
//   gam_i = 1/2 [F_x . R(theta_i) E2 - F_y . R(theta_i) E1]               (1 per node)
//
// All of them are scalar products of vectors that rotate together, so they vanish for any rigid
// motion. Their linear parts are the strains of the linear element: `psi_i` is
// `[w,x + theta_y, w,y - theta_x]` at node i and `gam_i` is `(v,x - u,y)/2 - theta_z`.
//
// The director is `d(r,s) = sum h_i d_i + f4 q`. The Green-Lagrange bending and tied shear
// strains, `sym(x,a . d,b)` and `x,a . d` at the tying points, therefore depend on the nodes
// only through `psi_i`, by the operators of the linear element with `w = 0`,
// `theta_y = psi_x`, `theta_x = -psi_y`. The two bubble unknowns are taken as the covariant
// components `x,a . q`; they are free parameters that are condensed out, so this choice does not
// change the element, and it makes the bubble operators those of the linear element too.
// Hence the energy is `1/2 e^T W e` with the constant condensed `W` of the linear element.
//
// Neglected, as in the linear element: the `zeta^2` part of the Green-Lagrange strain, of
// relative order `h kappa` against the bending strain.

/// Number of generalised strains: membrane (3), `psi` (3 nodes x 2), drilling (3).
const N_STRAIN: usize = 12;
type VecStrain = SVector<f64, N_STRAIN>;
type MatStrain = SMatrix<f64, N_STRAIN, N_STRAIN>;

/// Stiffness `W` of the generalised strains, from the linear element.
///
/// The bubble-condensed membrane, bending, shear and coupling block is `P^T K P`, where `K` is
/// [`compute_ke_local`] without drilling and `P` gives nodal displacements that produce each unit
/// strain. The drilling block integrates the penalty on `sum h_i gam_i`.
fn section_stiffness(pre: &Mitc3Precomputed) -> MatStrain {
    let mut no_drill = pre.clone();
    no_drill.k_drill = 0.0;
    let k = compute_ke_local(&no_drill);

    let mut p = SMatrix::<f64, 18, 9>::zeros();
    for i in 0..3 {
        let (x, y) = (pre.local_coords[2 * i], pre.local_coords[2 * i + 1]);
        p[(6 * i, 0)] = x; // Exx
        p[(6 * i + 1, 1)] = y; // Eyy
        p[(6 * i, 2)] = y; // 2 Exy
        p[(6 * i + 4, 3 + 2 * i)] = 1.0; // psi_x = theta_y
        p[(6 * i + 3, 4 + 2 * i)] = -1.0; // psi_y = -theta_x
    }

    let mut w = MatStrain::zeros();
    w.fixed_view_mut::<9, 9>(0, 0).copy_from(&(p.transpose() * k * p));
    for gp in 0..N_GAUSS {
        let h = shape_functions(GAUSS_R[gp], GAUSS_S[gp]);
        let mut block = w.fixed_view_mut::<3, 3>(9, 9);
        block += (GAUSS_W[gp] * pre.area * pre.k_drill) * (h * h.transpose());
    }
    w
}

/// Coefficients of the finite rotation
/// `R(theta) a = c a + s theta x a + k theta (theta . a)` and their first and second derivatives
/// with respect to `x = theta . theta`.
struct RotationCoefficients {
    c: [f64; 3],
    s: [f64; 3],
    k: [f64; 3],
}

impl RotationCoefficients {
    fn new(theta: &Vector3<f64>) -> Self {
        let x = theta.dot(theta);
        let (c, s, s1, s2, k, k1, k2);
        if x < 0.25 {
            // sum_n (-x)^n / (2n + m)!, with m = 1 for s and m = 2 for k.
            let series = |m: usize| {
                let mut out = [0.0_f64; 3];
                let mut factorial = 1.0;
                for j in 1..=m {
                    factorial *= j as f64;
                }
                let mut sign = 1.0;
                for n in 0..9_usize {
                    let a = sign / factorial;
                    let nf = n as f64;
                    out[0] += a * x.powi(n as i32);
                    if n >= 1 {
                        out[1] += a * nf * x.powi(n as i32 - 1);
                    }
                    if n >= 2 {
                        out[2] += a * nf * (nf - 1.0) * x.powi(n as i32 - 2);
                    }
                    factorial *= ((2 * n + m + 1) * (2 * n + m + 2)) as f64;
                    sign = -sign;
                }
                out
            };
            [s, s1, s2] = series(1);
            [k, k1, k2] = series(2);
            c = 1.0 - x * k;
        } else {
            let angle = x.sqrt();
            c = angle.cos();
            s = angle.sin() / angle;
            k = (1.0 - c) / x;
            s1 = (c - s) / (2.0 * x);
            s2 = -(0.5 * s + 3.0 * s1) / (2.0 * x);
            k1 = (0.5 * s - k) / x;
            k2 = (0.5 * s1 - 2.0 * k1) / x;
        }
        Self { c: [c, -0.5 * s, -0.5 * s1], s: [s, s1, s2], k: [k, k1, k2] }
    }

    /// `R(theta) a`.
    fn rotate(&self, theta: &Vector3<f64>, a: &Vector3<f64>) -> Vector3<f64> {
        self.c[0] * a + self.s[0] * theta.cross(a) + self.k[0] * theta.dot(a) * theta
    }

    /// Gradient of `p . R(theta) a` with respect to `theta`.
    fn gradient(&self, theta: &Vector3<f64>, p: &Vector3<f64>, a: &Vector3<f64>) -> Vector3<f64> {
        let beta = a.cross(p);
        let (tp, ta) = (theta.dot(p), theta.dot(a));
        let g1 = self.c[1] * p.dot(a) + self.s[1] * theta.dot(&beta) + self.k[1] * tp * ta;
        2.0 * g1 * theta + self.s[0] * beta + self.k[0] * (ta * p + tp * a)
    }

    /// Matrix `d(R(theta) a)/d theta`.
    fn derivative(&self, theta: &Vector3<f64>, a: &Vector3<f64>) -> Matrix3<f64> {
        let row = |p: Vector3<f64>| self.gradient(theta, &p, a).transpose();
        Matrix3::from_rows(&[row(Vector3::x()), row(Vector3::y()), row(Vector3::z())])
    }

    /// Hessian of `p . R(theta) a` with respect to `theta`.
    fn hessian(&self, theta: &Vector3<f64>, p: &Vector3<f64>, a: &Vector3<f64>) -> Matrix3<f64> {
        let beta = a.cross(p);
        let (tp, ta) = (theta.dot(p), theta.dot(a));
        let m = ta * p + tp * a;
        let g = |n: usize| self.c[n] * p.dot(a) + self.s[n] * theta.dot(&beta) + self.k[n] * tp * ta;
        let v = self.s[1] * beta + self.k[1] * m;
        2.0 * g(1) * Matrix3::identity()
            + 4.0 * g(2) * theta * theta.transpose()
            + 2.0 * (theta * v.transpose() + v * theta.transpose())
            + self.k[0] * (p * a.transpose() + a * p.transpose())
    }
}

/// The generalised strains `e` of a state and their derivative `b = de/du`, in local axes.
struct NonlinearStrain {
    e: VecStrain,
    b: SMatrix<f64, N_STRAIN, 18>,
    f_x: Vector3<f64>,
    f_y: Vector3<f64>,
    theta: [Vector3<f64>; 3],
    rotation: [RotationCoefficients; 3],
}

impl NonlinearStrain {
    fn new(pre: &Mitc3Precomputed, u_local: &Vec18) -> Self {
        let dh = &pre.dh;
        let (e1, e2, e3) = (Vector3::x(), Vector3::y(), Vector3::z());
        let h_mat = displacement_gradient(pre, u_local);
        let f_x: Vector3<f64> = e1 + h_mat.column(0);
        let f_y: Vector3<f64> = e2 + h_mat.column(1);
        let theta: [Vector3<f64>; 3] =
            core::array::from_fn(|i| u_local.fixed_rows::<3>(6 * i + 3).into_owned());
        let rotation: [RotationCoefficients; 3] =
            core::array::from_fn(|i| RotationCoefficients::new(&theta[i]));

        let mut e = VecStrain::zeros();
        let mut b = SMatrix::<f64, N_STRAIN, 18>::zeros();
        e.fixed_rows_mut::<3>(0).copy_from(&gl_strain_voigt(&h_mat));
        b.fixed_rows_mut::<3>(0).copy_from(&(compute_b_l(dh) + compute_b_nl(dh, &h_mat)));

        for i in 0..3 {
            let (rot, th) = (&rotation[i], &theta[i]);
            let (t1, t2, d) = (rot.rotate(th, &e1), rot.rotate(th, &e2), rot.rotate(th, &e3));
            let (px, py, gz) = (3 + 2 * i, 4 + 2 * i, 9 + i);
            e[px] = f_x.dot(&d);
            e[py] = f_y.dot(&d);
            e[gz] = 0.5 * (f_x.dot(&t2) - f_y.dot(&t1));
            for j in 0..3 {
                let (hx, hy) = (dh[(0, j)], dh[(1, j)]);
                for k in 0..3 {
                    b[(px, 6 * j + k)] = hx * d[k];
                    b[(py, 6 * j + k)] = hy * d[k];
                    b[(gz, 6 * j + k)] = 0.5 * (hx * t2[k] - hy * t1[k]);
                }
            }
            let g_x = rot.gradient(th, &f_x, &e3);
            let g_y = rot.gradient(th, &f_y, &e3);
            let g_z = 0.5 * (rot.gradient(th, &f_x, &e2) - rot.gradient(th, &f_y, &e1));
            for k in 0..3 {
                b[(px, 6 * i + 3 + k)] = g_x[k];
                b[(py, 6 * i + 3 + k)] = g_y[k];
                b[(gz, 6 * i + 3 + k)] = g_z[k];
            }
        }
        Self { e, b, f_x, f_y, theta, rotation }
    }

    /// `sum_a s_a d2e_a/du2` for the generalised stresses `s = W e`.
    fn geometric_stiffness(&self, pre: &Mitc3Precomputed, s: &VecStrain) -> Mat18 {
        let dh = &pre.dh;
        let (e1, e2, e3) = (Vector3::x(), Vector3::y(), Vector3::z());
        let mut k = Mat18::zeros();

        // Membrane: the forces s[0..3] on the quadratic part of E.
        for i in 0..3 {
            for j in 0..3 {
                let v = s[0] * dh[(0, i)] * dh[(0, j)]
                    + s[1] * dh[(1, i)] * dh[(1, j)]
                    + s[2] * (dh[(0, i)] * dh[(1, j)] + dh[(1, i)] * dh[(0, j)]);
                for c in 0..3 {
                    k[(6 * i + c, 6 * j + c)] += v;
                }
            }
        }

        for i in 0..3 {
            let (rot, th) = (&self.rotation[i], &self.theta[i]);
            let (sx, sy, sz) = (s[3 + 2 * i], s[4 + 2 * i], 0.5 * s[9 + i]);
            let (d1, d2, d3) =
                (rot.derivative(th, &e1), rot.derivative(th, &e2), rot.derivative(th, &e3));
            for j in 0..3 {
                let (hx, hy) = (dh[(0, j)], dh[(1, j)]);
                let block = (sx * hx + sy * hy) * d3 + sz * (hx * d2 - hy * d1);
                let mut upper = k.fixed_view_mut::<3, 3>(6 * j, 6 * i + 3);
                upper += block;
                let mut lower = k.fixed_view_mut::<3, 3>(6 * i + 3, 6 * j);
                lower += block.transpose();
            }
            let mut rotational = k.fixed_view_mut::<3, 3>(6 * i + 3, 6 * i + 3);
            rotational += rot.hessian(th, &(sx * self.f_x + sy * self.f_y), &e3)
                + sz * (rot.hessian(th, &self.f_x, &e2) - rot.hessian(th, &self.f_y, &e1));
        }
        k
    }
}

/// Compute internal force vector f_int (18) in GLOBAL coordinates.
///
/// `nonlinear = false` is `K u`. `nonlinear = true` is the gradient of the strain energy of
/// [`NonlinearStrain`], objective for finite rotations; its rotational components are conjugate
/// to the total rotation vector.
pub fn compute_fint_global(pre: &Mitc3Precomputed, u_global: &Vec18, nonlinear: bool) -> Vec18 {
    let u_local = global_to_local_disp(u_global, &pre.t3);
    if nonlinear {
        let strain = NonlinearStrain::new(pre, &u_local);
        let f_local = strain.b.transpose() * (section_stiffness(pre) * strain.e);
        return local_to_global_force(&f_local, &pre.t3);
    }
    let area = pre.area;
    let cm_raw = &pre.constitutive.cm_raw;
    let h = pre.thickness;
    let dh = &pre.dh;

    let mut f_int = Vec18::zeros();

    // Bending + shear (linear, condensed)
    let k_bs = compute_ke_local(pre) - {
        // Recompute just membrane + drilling to subtract
        let bm = b_membrane(dh);
        let km = area * (bm.transpose() * &pre.constitutive.cm * &bm);
        let mut kd = Mat18::zeros();
        for gp in 0..N_GAUSS {
            let bd = b_drill(GAUSS_R[gp], GAUSS_S[gp], dh);
            kd += (GAUSS_W[gp] * area * pre.k_drill) * (bd.transpose() * &bd);
        }
        km + kd
    };
    f_int += k_bs * &u_local;

    // Drilling
    for gp in 0..N_GAUSS {
        let bd = b_drill(GAUSS_R[gp], GAUSS_S[gp], dh);
        let drill_strain = &bd * &u_local;
        f_int += (pre.k_drill * GAUSS_W[gp] * area) * (bd.transpose() * &drill_strain);
    }

    // Membrane
    let bm = b_membrane(dh);
    let eps_m = &bm * &u_local;
    // Use cm_raw * eps → σ, then Bm^T * σ * h * area
    let sigma_m = cm_raw * &eps_m;
    f_int += (area * h) * (bm.transpose() * &sigma_m);

    // Transform to global
    local_to_global_force(&f_int, &pre.t3)
}

// ============================================================================
// Displacement / force transformations
// ============================================================================

fn global_to_local_disp(u_global: &Vec18, t3: &Matrix3<f64>) -> Vec18 {
    let mut u_local = Vec18::zeros();
    for i in 0..6 {
        let g = u_global.fixed_rows::<3>(3 * i);
        let l = t3 * g;
        u_local.fixed_rows_mut::<3>(3 * i).copy_from(&l);
    }
    u_local
}

fn local_to_global_force(f_local: &Vec18, t3: &Matrix3<f64>) -> Vec18 {
    let mut f_global = Vec18::zeros();
    let t3t = t3.transpose();
    for i in 0..6 {
        let l = f_local.fixed_rows::<3>(3 * i);
        let g = &t3t * &l;
        f_global.fixed_rows_mut::<3>(3 * i).copy_from(&g);
    }
    f_global
}

// ============================================================================
// Body load
// ============================================================================

/// Compute body load vector f_body (18) in GLOBAL coordinates.
///
/// Integrates `f = ∫ Nᵀ · (ρ · h · g) dA` over the element area.
/// Only translational DOFs (indices 0,1,2 of each node block) receive
/// contributions; rotational DOFs (3,4,5) are zero.
///
/// `gravity` is the body-force acceleration vector in global coordinates [gx, gy, gz].
pub fn compute_body_load_global(
    pre: &Mitc3Precomputed,
    rho: f64,
    gravity: &Vector3<f64>,
) -> Vec18 {
    let area = pre.area;
    let h = pre.thickness;
    let rho_h = rho * h;

    let mut f_local = Vec18::zeros();

    for gp in 0..N_GAUSS {
        let hf = shape_functions(GAUSS_R[gp], GAUSS_S[gp]);
        let w = GAUSS_W[gp];

        // Transform gravity to local coordinates
        let g_local = pre.t3 * gravity;

        for i in 0..3 {
            let contrib = hf[i] * rho_h * w * area;
            // Translational DOFs only (0,1,2 of each 6-DOF node block)
            for k in 0..3 {
                f_local[6 * i + k] += contrib * g_local[k];
            }
        }
    }

    // Transform to global
    local_to_global_force(&f_local, &pre.t3)
}

// ============================================================================
// Geometric stiffness (global)
// ============================================================================

/// Compute geometric stiffness K_σ (18×18) in GLOBAL coordinates.
///
/// `sigma_membrane` = [σxx, σyy, σxy] in local coordinates.
pub fn compute_k_sigma_global(
    pre: &Mitc3Precomputed,
    sigma_membrane: &Vector3<f64>,
) -> Mat18 {
    let k_local = compute_k_sigma_local(pre, sigma_membrane);
    transform_to_global(&k_local, &pre.t3)
}

// ============================================================================
// Stress / Strain Recovery
// ============================================================================

/// K_G prestress at the centroid in the element-local frame, [sxx, syy, sxy] (Pa).
/// Uses the section resultant (A eps_m + B kappa)/h, not the output membrane stress.
pub fn compute_prestress_membrane_stress(
    pre: &Mitc3Precomputed,
    u_global: &Vec18,
) -> [f64; 3] {
    let u_local = global_to_local_disp(u_global, &pre.t3);
    let eps_m = b_membrane(&pre.dh) * u_local;
    let bk = b_kappa_ext(1.0 / 3.0, 1.0 / 3.0, &pre.j_inv);
    let kappa = bk.fixed_columns::<18>(0) * u_local;
    // Deliberately exclude W_02 = D E2: L28 of rotating-local-tip-modes
    // found only degenerate-sliver sensitivity, not evidence for changing
    // isotropic/symmetric shells. Output stress recovery remains unchanged.
    let sigma = (pre.constitutive.cm * eps_m
        + pre.constitutive.cb_coupling * kappa) / pre.thickness;
    [sigma[0], sigma[1], sigma[2]]
}

/// Compute element stress and strain at the element centroid (r=1/3, s=1/3).
///
/// Returns `([sx, sy, sxy, 0, 0, 0], [exx, eyy, exy, 0, 0, 0])`.
///
/// # Arguments
/// * `u_global` - 18-DOF global displacement vector
/// * `z_factor` - Normalized through-thickness position: 0.0=mid, ±0.5=top/bottom
/// * `stress_type` - 0=membrane only, 1=bending only, 2=total
pub fn compute_element_stress(
    pre: &Mitc3Precomputed,
    u_global: &Vec18,
    z_factor: f64,
    stress_type: u8,
) -> ([f64; 6], [f64; 6]) {
    let u_local = global_to_local_disp(u_global, &pre.t3);
    let cm_raw = &pre.constitutive.cm_raw;
    let h = pre.thickness;
    let dh = &pre.dh;

    // Membrane (constant for CST)
    let bm = b_membrane(dh);
    let eps_m = bm * &u_local;
    let sig_m = cm_raw * eps_m;

    // Bending at centroid (r=1/3, s=1/3)
    let r_c = 1.0_f64 / 3.0;
    let s_c = 1.0_f64 / 3.0;
    let bk_ext = b_kappa_ext(r_c, s_c, &pre.j_inv);
    // Extract the first 18 columns (condensed, ignoring bubble DOFs)
    let bk18 = bk_ext.fixed_columns::<18>(0).into_owned();
    let kappa = bk18 * &u_local;
    let z = z_factor * h;
    let sig_b = cm_raw * kappa * z;

    // Apply stress_type flag
    let sig: nalgebra::Vector3<f64> = match stress_type {
        0 => sig_m,
        1 => sig_b,
        _ => sig_m + sig_b,
    };
    let eps_total: nalgebra::Vector3<f64> = match stress_type {
        0 => eps_m,
        1 => kappa * z,
        _ => eps_m + kappa * z,
    };

    let sigma6 = [sig[0], sig[1], 0.0, sig[2], 0.0, 0.0];
    let eps6 = [eps_total[0], eps_total[1], 0.0, eps_total[2], 0.0, 0.0];
    (sigma6, eps6)
}

// ============================================================================
// Tests
// ============================================================================

#[cfg(test)]
mod tests {

    #[test]
    fn the_stiffness_does_not_depend_on_the_length_unit() {
        // The same triangle in metres and in millimetres. Forces per unit of displacement scale with
        // E h, that is 1e-3 in N/mm against N/m; each rotation index adds one factor of length.
        let build = |scale: f64| {
            let coords = [0.0, 0.0, 0.0, 1.0, 0.1, 0.0, 0.2, 0.9, 0.3].map(|x| x * scale);
            let h = 0.04 * scale;
            let mat = crate::isotropic::IsotropicMaterial::new(7.0e10 / (scale * scale), 0.3, 1.0);
            compute_ke_global(&Mitc3Precomputed::new(&coords, mat.constitutive(h, 5.0 / 6.0), h, 1.0))
        };
        let (metres, millimetres) = (build(1.0), build(1000.0));
        for i in 0..18 {
            for j in 0..18 {
                let rotations = (i % 6 / 3 + j % 6 / 3) as i32;
                let expected = metres[(i, j)] * 1000.0_f64.powi(rotations - 1);
                let size = metres[(i, i)].max(metres[(j, j)]) * 1000.0_f64.powi(rotations - 1);
                assert!(
                    (millimetres[(i, j)] - expected).abs() < 1e-9 * size,
                    "entry ({i}, {j}): {} against {expected}",
                    millimetres[(i, j)]
                );
            }
        }
    }

    // Analytic affine membrane strain and constant curvature on a flat element.
    fn prestress_case(coupled: bool, membrane: bool) {
        let mut pre = make_pre();
        if coupled {
            pre.constitutive.cb_coupling = pre.constitutive.cm * (pre.thickness / 6.0);
        }
        let coords = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        let mut u = Vec18::zeros();
        for (i, [x, y, _]) in coords.iter().enumerate() {
            // Physical rotations: kappa = [theta_y,x, -theta_x,y,
            //                                theta_y,y - theta_x,x].
            u[6 * i + 3] = -0.003 * y;
            u[6 * i + 4] = 0.002 * x + 0.004 * y;
            if membrane {
                u[6 * i] = 0.001 * x + 0.0002 * y;
                u[6 * i + 1] = -0.0003 * y;
            }
        }
        let (old, strain) = super::compute_element_stress(&pre, &u, 0.0, 0);
        let eps = Vector3::new(strain[0], strain[1], strain[3]);
        let local = global_to_local_disp(&u, &pre.t3);
        let kappa = b_kappa_ext(1.0 / 3.0, 1.0 / 3.0, &pre.j_inv).fixed_columns::<18>(0) * local;
        // Use the existing recovery operator's curvature: this tests the
        // constitutive addition, not its geometric-map regularization.
        assert!(kappa.norm() > 1e-3);
        let expected = (pre.constitutive.cm * eps
            + pre.constitutive.cb_coupling * kappa) / pre.thickness;
        let actual = Vector3::from(super::compute_prestress_membrane_stress(&pre, &u));
        assert!((actual - expected).norm() <= 1e-14 * expected.norm().max(1.0));
        let old = Vector3::new(old[0], old[1], old[3]);
        if !coupled {
            assert!((actual - old).norm() <= 1e-14 * old.norm().max(1.0));
        } else if !membrane {
            assert!(old.norm() < 1e-10);
            assert!(actual.norm() > 1.0);
        }
    }

    #[test]
    fn prestress_isotropic_preserves_membrane() { prestress_case(false, true); }

    #[test]
    fn prestress_unsymmetric_pure_bending() { prestress_case(true, false); }

    #[test]
    fn prestress_unsymmetric_mixed() { prestress_case(true, true); }
    use super::*;
    use crate::elements::corotational_utils;
    use crate::materials::isotropic::IsotropicMaterial;
    use crate::materials::Material;
    use nalgebra::Rotation3;

    /// Build a simple flat right-triangle in the XY plane.
    /// Nodes: (0,0,0), (1,0,0), (0,1,0)
    fn make_pre() -> Mitc3Precomputed {
        let thickness = 0.01_f64;
        let mat = IsotropicMaterial::new(2.0e11, 0.3, 7800.0);
        let shell = mat.constitutive(thickness, 5.0 / 6.0);
        let node_coords: [f64; 9] = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0];
        Mitc3Precomputed::new(&node_coords, shell, thickness, 1.0)
    }

    #[test]
    fn test_polar_decomposition_shared_function() {
        let theta = std::f64::consts::FRAC_PI_4;
        let r_exp = Matrix3::new(
            theta.cos(), -theta.sin(), 0.0,
            theta.sin(), theta.cos(), 0.0,
            0.0, 0.0, 1.0,
        );
        let h = r_exp - Matrix3::identity();
        let (r, _u) = corotational_utils::polar_decomposition(&h);
        assert!((r - r_exp).norm() < 1e-10, "shared polar decomposition must recover rigid rotation");
    }

    #[test]
    fn test_corotational_initial_frame_xy_plane() {
        let coords = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
        ];
        let frame = update_corotational_frame_mitc3(&coords);
        assert!((frame.e3 - Vector3::new(0.0, 0.0, 1.0)).norm() < 1e-12);
    }

    #[test]
    fn test_build_t18_deformed_identity_blocks_undeformed() {
        let coords = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
        ];
        let frame = update_corotational_frame_mitc3(&coords);
        let t18 = build_t18_deformed(&frame);
        for i in 0..18 {
            for j in 0..18 {
                let expected = if i == j { 1.0 } else { 0.0 };
                assert!(
                    (t18[(i, j)] - expected).abs() < 1e-12,
                    "T18 identity mismatch at ({i},{j})"
                );
            }
        }
    }

    #[test]
    fn test_compute_kt_corotational_is_symmetric() {
        let pre = make_pre();
        let u = [
            1e-4, -2e-4, 1e-4, 0.0, 0.0, 0.0,
            -1e-4, 1e-4, -2e-4, 0.0, 0.0, 0.0,
            2e-4, 1e-4, 1e-4, 0.0, 0.0, 0.0,
        ];
        let k = compute_kt_corotational(&pre, &u);
        for i in 0..18 {
            for j in 0..18 {
                assert!((k[(i, j)] - k[(j, i)]).abs() < 1e-10);
            }
        }
    }

    #[test]
    fn test_compute_kt_corotational_linear_consistency_small_u() {
        let pre = make_pre();
        let u = [
            1e-8, -2e-8, 1e-8, 0.0, 0.0, 0.0,
            -1e-8, 1e-8, -2e-8, 0.0, 0.0, 0.0,
            2e-8, 1e-8, 1e-8, 0.0, 0.0, 0.0,
        ];
        let mut u_vec = Vec18::zeros();
        for i in 0..18 {
            u_vec[i] = u[i];
        }
        let k_tl = compute_kt_global(&pre, &u_vec);
        let k_coro = compute_kt_corotational(&pre, &u);
        let k_tl_dyn = DMatrix::from_column_slice(18, 18, k_tl.as_slice());

        let diff = &k_coro - &k_tl_dyn;
        let denom = k_tl_dyn.norm().max(1.0);
        let rel = diff.norm() / denom;
        assert!(rel < 1e-3, "small-displacement corotational vs TL mismatch: rel={rel:e}");
    }

    #[test]
    fn test_body_load_global_zero_gravity() {
        let pre = make_pre();
        let g = Vector3::zeros();
        let f = compute_body_load_global(&pre, 7800.0, &g);
        assert!(f.norm() < 1e-12, "zero gravity → zero body load");
    }

    #[test]
    fn test_body_load_global_z_gravity() {
        let pre = make_pre();
        let g = Vector3::new(0.0, 0.0, -9.81);
        let f = compute_body_load_global(&pre, 7800.0, &g);

        // Only translational z-DOFs should be non-zero
        for i in 0..3 {
            // x, y translational and all rotational DOFs must be ~0
            assert!(f[6 * i].abs() < 1e-10, "node {i} fx should be ~0");
            assert!(f[6 * i + 1].abs() < 1e-10, "node {i} fy should be ~0");
            assert!(f[6 * i + 2].abs() > 1e-6, "node {i} fz should be nonzero");
            for k in 3..6 {
                assert!(f[6 * i + k].abs() < 1e-12, "node {i} rotational dof {k} should be 0");
            }
        }

        // Total z-force = ρ·h·g·area (area = 0.5 for this triangle)
        let area = 0.5_f64;
        let h = 0.01_f64;
        let rho = 7800.0_f64;
        let expected_total_fz = rho * h * (-9.81) * area;
        let total_fz: f64 = (0..3).map(|i| f[6 * i + 2]).sum();
        assert!(
            (total_fz - expected_total_fz).abs() < 1e-6,
            "total fz: got {total_fz}, expected {expected_total_fz}"
        );
    }

    #[test]
    fn test_k_sigma_global_zero_stress() {
        let pre = make_pre();
        let sigma = Vector3::zeros();
        let k = compute_k_sigma_global(&pre, &sigma);
        assert!(k.norm() < 1e-12, "zero stress → zero K_sigma");
    }

    #[test]
    fn test_k_sigma_global_symmetric() {
        let pre = make_pre();
        let sigma = Vector3::new(1.0e6, 0.5e6, 0.2e6);
        let k = compute_k_sigma_global(&pre, &sigma);
        let diff = k - k.transpose();
        assert!(
            diff.norm() < 1e-6 * k.norm().max(1.0),
            "K_sigma_global must be symmetric"
        );
    }

    #[test]
    fn test_k_sigma_global_matches_local_transformed() {
        let pre = make_pre();
        let sigma = Vector3::new(1.0e6, 0.5e6, 0.2e6);
        let k_local = compute_k_sigma_local(&pre, &sigma);
        let k_global_direct = compute_k_sigma_global(&pre, &sigma);
        let k_global_manual = transform_to_global(&k_local, &pre.t3);
        let diff = k_global_direct - k_global_manual;
        assert!(diff.norm() < 1e-6, "compute_k_sigma_global must equal transform(k_local)");
    }

    // ─────────────────────────────────────────────────────────────────────────
    // Global stiffness invariants: symmetry, PSD, rigid body, patch tests
    // ─────────────────────────────────────────────────────────────────────────

    /// Global coordinates of node `i` reconstructed from the element frame.
    ///
    /// `t3` maps global -> local (``local = t3 * global``), so the inverse is
    /// ``global = t3^T * local`` with the local z coordinate zero. This keeps
    /// the rigid-body helper generic even though MITC3 exposes no
    /// ``initial_coords_3d`` field.
    fn node_global_coords(pre: &Mitc3Precomputed, i: usize) -> Vector3<f64> {
        let x_local = pre.local_coords[2 * i];
        let y_local = pre.local_coords[2 * i + 1];
        pre.t3.transpose() * Vector3::new(x_local, y_local, 0.0)
    }

    /// Element centroid from the reconstructed global coordinates.
    fn element_centroid(pre: &Mitc3Precomputed) -> Vector3<f64> {
        let mut c = Vector3::zeros();
        for i in 0..3 {
            c += node_global_coords(pre, i);
        }
        c / 3.0
    }

    /// Physical rigid-body field: ``u = t + omega x (x - x_c)``, ``theta = omega``.
    ///
    /// This is the definition of a rigid body motion and does not depend on the
    /// element's own kinematic conventions, so it is the right way to test
    /// rigid-body invariance.
    fn rigid_body_mode(
        pre: &Mitc3Precomputed,
        translation: Vector3<f64>,
        omega: Vector3<f64>,
    ) -> Vec18 {
        let centroid = element_centroid(pre);
        let mut u = Vec18::zeros();
        for i in 0..3 {
            let x = node_global_coords(pre, i);
            let disp = translation + omega.cross(&(x - centroid));
            for k in 0..3 {
                u[6 * i + k] = disp[k];
                u[6 * i + 3 + k] = omega[k];
            }
        }
        u
    }

    fn rigid_body_modes(pre: &Mitc3Precomputed) -> [(&'static str, Vec18); 6] {
        let z = Vector3::zeros();
        let ex = Vector3::new(1.0, 0.0, 0.0);
        let ey = Vector3::new(0.0, 1.0, 0.0);
        let ez = Vector3::new(0.0, 0.0, 1.0);
        [
            ("translation x", rigid_body_mode(pre, ex, z)),
            ("translation y", rigid_body_mode(pre, ey, z)),
            ("translation z", rigid_body_mode(pre, ez, z)),
            ("rotation x", rigid_body_mode(pre, z, ex)),
            ("rotation y", rigid_body_mode(pre, z, ey)),
            ("rotation z", rigid_body_mode(pre, z, ez)),
        ]
    }

    /// ``|K u| / (|K| |u|)``: scale-free measure of an invariant residual.
    fn scaled_residual(k: &Mat18, u: &Vec18) -> f64 {
        let denom = k.norm() * u.norm();
        if denom > 0.0 { (k * u).norm() / denom } else { 0.0 }
    }

    #[test]
    fn test_ke_global_is_symmetric() {
        let pre = make_pre();
        let k = compute_ke_global(&pre);
        let asymmetry = (&k - k.transpose()).norm() / k.norm();
        assert!(
            asymmetry < 1e-12,
            "K_global must be symmetric: relative asymmetry = {asymmetry:.3e}"
        );
    }

    #[test]
    fn test_ke_global_is_positive_semidefinite() {
        let pre = make_pre();
        let k = compute_ke_global(&pre);
        let symmetric_part = (&k + k.transpose()) * 0.5;
        let eigenvalues = nalgebra::SymmetricEigen::new(symmetric_part).eigenvalues;
        let lambda_min = eigenvalues.iter().cloned().fold(f64::INFINITY, f64::min);
        let lambda_max = eigenvalues.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        assert!(
            lambda_min > -1e-9 * lambda_max,
            "K_global must be positive semi-definite: \
             lambda_min = {lambda_min:.6e}, lambda_max = {lambda_max:.6e}"
        );
    }

    #[test]
    fn test_ke_global_leaves_all_six_rigid_body_modes_free() {
        let pre = make_pre();
        let k = compute_ke_global(&pre);

        let mut worst_label = "";
        let mut worst_residual = 0.0_f64;
        for (label, u) in rigid_body_modes(&pre) {
            let residual = scaled_residual(&k, &u);
            if residual > worst_residual {
                worst_label = label;
                worst_residual = residual;
            }
        }

        assert!(
            worst_residual < 1e-10,
            "all six rigid-body modes must be in the null space of K_global; \
             worst is '{worst_label}' with |K u| / (|K| |u|) = {worst_residual:.3e}"
        );
    }

    #[test]
    fn test_membrane_patch_reproduces_constant_strain_at_every_gauss_point() {
        let pre = make_pre();

        // u = a x + b y, v = c x + d y  =>  eps = [a, d, b + c], constant.
        let (a, b, c, d) = (1.0e-3, -4.0e-4, 2.0e-4, 7.0e-4);
        let mut u = Vec18::zeros();
        for i in 0..3 {
            let x = pre.local_coords[2 * i];
            let y = pre.local_coords[2 * i + 1];
            u[6 * i] = a * x + b * y;
            u[6 * i + 1] = c * x + d * y;
        }

        let expected = Vector3::new(a, d, b + c);
        let bm = b_membrane(&pre.dh);
        for g in 0..N_GAUSS {
            let eps = &bm * &u;
            let error = (eps - expected).norm() / expected.norm();
            // 1e-10 relative is far above the measured round-off of this
            // operator (~4e-12 for a 1e-3 field) and far below any real
            // formulation error, which would be O(1) relative.
            assert!(
                error < 1e-10,
                "membrane patch test at Gauss point {g}: eps = {eps:?}, \
                 expected = {expected:?}, relative error = {error:.3e}"
            );
        }
    }

    #[test]
    fn test_bending_patch_reproduces_constant_curvature_at_every_gauss_point() {
        let pre = make_pre();

        // w = 0.5 kxx x^2 with theta_y = dw/dx = kxx x  =>  kappa = [kxx, 0, 0].
        let kxx = 1.0e-3;
        let mut u20 = Vec20::zeros();
        for i in 0..3 {
            let x = pre.local_coords[2 * i];
            u20[6 * i + 2] = 0.5 * kxx * x * x;
            u20[6 * i + 4] = kxx * x;
        }

        // Entries 18 (theta_x4) and 19 (theta_y4) are the two internal bubble
        // rotations. `b_kappa_ext` is built from the ENRICHED shape derivatives
        // fi = hi - f4/3, so a constant-curvature state is represented only when
        // the bubble rotations carry the field value at the bubble node (the
        // element centroid in local coordinates); zeroing them instead feeds the
        // operator a NON-constant-curvature field and it correctly returns a
        // non-constant curvature.
        //
        // This is the API-forced deviation from the MITC4 reference: MITC4's
        // nodal `b_kappa` is unenriched, so its patch test needs no bubble DOF.
        // MITC3 exposes only the enriched 3x20 operator.
        let x_centroid = (pre.local_coords[0] + pre.local_coords[2] + pre.local_coords[4]) / 3.0;
        u20[19] = kxx * x_centroid; // theta_y4 = theta_y(centroid)
        u20[18] = 0.0; // theta_x4 = theta_x(centroid) = 0

        let expected = Vector3::new(kxx, 0.0, 0.0);
        for g in 0..N_GAUSS {
            let kappa = b_kappa_ext(GAUSS_R[g], GAUSS_S[g], &pre.j_inv) * u20;
            let error = (kappa - expected).norm() / expected.norm();
            // Same rationale as the membrane patch: ~4e-12 round-off for a
            // 1e-3 field vs. O(1) for a real formulation error.
            assert!(
                error < 1e-10,
                "bending patch test at Gauss point {g}: kappa = {kappa:?}, \
                 expected = {expected:?}, relative error = {error:.3e}"
            );
        }
    }
    // ─────────────────────────────────────────────────────────────────────────
    // Mass matrix invariants
    // ─────────────────────────────────────────────────────────────────────────

    /// Total translational mass per direction: the sum of the 3x3 sub-block of
    /// one direction.  For a consistent mass matrix built from a partition of
    /// unity this equals `rho * h * A` exactly, for every element type.
    fn translational_mass_per_direction(m: &Mat18) -> [f64; 3] {
        let mut totals = [0.0; 3];
        for (d, total) in totals.iter_mut().enumerate() {
            let mut sum = 0.0;
            for i in (d..18).step_by(6) {
                for j in (d..18).step_by(6) {
                    sum += m[(i, j)];
                }
            }
            *total = sum;
        }
        totals
    }

    /// Total rotary-inertia mass per rotation direction: `rho * h^3 / 12 * A`.
    fn rotary_mass_per_direction(m: &Mat18) -> [f64; 3] {
        let mut totals = [0.0; 3];
        for (k, total) in totals.iter_mut().enumerate() {
            let mut sum = 0.0;
            for i in (3 + k..18).step_by(6) {
                for j in (3 + k..18).step_by(6) {
                    sum += m[(i, j)];
                }
            }
            *total = sum;
        }
        totals
    }

    #[test]
    fn test_me_global_is_symmetric_and_positive_semidefinite() {
        let pre = make_pre();
        let m = compute_me_global(&pre, 7800.0);

        let asymmetry = (&m - m.transpose()).norm() / m.norm();
        assert!(
            asymmetry < 1e-14,
            "M_global must be symmetric: relative asymmetry = {asymmetry:.3e}"
        );

        let symmetric_part = (&m + m.transpose()) * 0.5;
        let eigenvalues = nalgebra::SymmetricEigen::new(symmetric_part).eigenvalues;
        let lambda_min = eigenvalues.iter().cloned().fold(f64::INFINITY, f64::min);
        let lambda_max = eigenvalues
            .iter()
            .cloned()
            .fold(f64::NEG_INFINITY, f64::max);
        assert!(
            lambda_min > -1e-12 * lambda_max,
            "M_global must be positive semi-definite: \
             lambda_min = {lambda_min:.6e}, lambda_max = {lambda_max:.6e}"
        );
    }

    #[test]
    fn test_me_global_total_translational_mass_is_rho_h_a() {
        let pre = make_pre();
        let rho = 7800.0;
        let m = compute_me_global(&pre, rho);
        let expected = rho * pre.thickness * pre.area;

        for (d, total) in translational_mass_per_direction(&m).iter().enumerate() {
            let error = (total - expected).abs() / expected;
            assert!(
                error < 1e-14,
                "direction {d}: total mass {total:.6e} != rho*h*A {expected:.6e} \
                 (relative error {error:.3e})"
            );
        }
    }

    #[test]
    fn test_me_global_matches_the_exact_linear_triangle_coefficients() {
        let pre = make_pre();
        let rho = 7800.0;
        let m = compute_me_global(&pre, rho);
        let mass = rho * pre.thickness * pre.area;

        // Linear-triangle consistent mass: per translational direction
        // M_ii = m/6 and M_ij = m/12.  The 3-point rule is exact for these
        // quadratic products, so the tolerance is round-off.
        for d in 0..3 {
            for i in 0..3 {
                for j in 0..3 {
                    let expected = if i == j { mass / 6.0 } else { mass / 12.0 };
                    let actual = m[(6 * i + d, 6 * j + d)];
                    let error = (actual - expected).abs() / mass;
                    assert!(
                        error < 1e-14,
                        "M[{i},{j}] direction {d}: {actual:.6e} != {expected:.6e} \
                         (relative error {error:.3e})"
                    );
                }
            }
        }
    }

    #[test]
    fn test_me_global_rotary_inertia_is_rho_h3_a_over_12() {
        let pre = make_pre();
        let rho = 7800.0;
        let m = compute_me_global(&pre, rho);
        let expected = rho * pre.thickness.powi(3) / 12.0 * pre.area;

        for (k, total) in rotary_mass_per_direction(&m).iter().enumerate() {
            let error = (total - expected).abs() / expected;
            assert!(
                error < 1e-14,
                "rotation direction {k}: rotary mass {total:.6e} != \
                 rho*h^3/12*A {expected:.6e} (relative error {error:.3e})"
            );
        }
    }

    // ─────────────────────────────────────────────────────────────────────────
    // Strain-smoothed membrane field (Lee & Lee 2019, Eqs. 15-18)
    // ─────────────────────────────────────────────────────────────────────────

    /// The triangle frame the smoothing needs, taken from the precomputed data.
    fn triangle_frame(pre: &Mitc3Precomputed) -> crate::elements::smoothing::TriangleFrame {
        crate::elements::smoothing::TriangleFrame {
            j_mat: pre.j_mat,
            area: pre.area,
            normal: Vector3::new(pre.t3[(2, 0)], pre.t3[(2, 1)], pre.t3[(2, 2)]),
            frame: pre.t3,
        }
    }

    #[test]
    fn union_rotation_rotates_the_full_six_dof_block() {
        // Issue #2: `union_rotation` filled only the translational 3x3 block, so
        // `transform_union_to_global` = T^T K T annihilated every rotational DOF.
        // The 6-DOF node block must carry the frame in BOTH the translational and
        // the rotational slots, which also makes T orthogonal and non-singular.
        let pre = make_pre();
        let frames = [pre.t3; SMOOTHED_UNION_NODES];
        let t = union_rotation(&frames);

        assert!(
            t.determinant().abs() > 1e-12,
            "union_rotation must be non-singular; a zero rotational block makes it singular"
        );
        for slot in 0..SMOOTHED_UNION_NODES {
            let base = 6 * slot;
            for a in 0..3 {
                for b in 0..3 {
                    assert!((t[(base + a, base + b)] - pre.t3[(a, b)]).abs() < 1e-12);
                    assert!(
                        (t[(base + 3 + a, base + 3 + b)] - pre.t3[(a, b)]).abs() < 1e-12,
                        "the rotational block must equal the frame (issue #2)"
                    );
                }
            }
        }

        // An orthogonal transform preserves the Frobenius norm of any stiffness.
        let mut k = MatUnion::zeros();
        for i in 0..k.nrows() {
            k[(i, i)] = 1.0 + i as f64;
        }
        let rotated = transform_union_to_global(&k, &frames);
        assert!(
            (rotated.norm() - k.norm()).abs() < 1e-10 * k.norm(),
            "an orthogonal union rotation must preserve the stiffness norm"
        );
    }

    /// The 18 local nodal displacements of the linear field
    /// `u = [a x + b y, c x + d y]`, whose constant strain is `[a, d, b + c]`.
    fn linear_field(pre: &Mitc3Precomputed, a: f64, b: f64, c: f64, d: f64) -> Vec18 {
        let mut u = Vec18::zeros();
        for i in 0..3 {
            let x = pre.local_coords[2 * i];
            let y = pre.local_coords[2 * i + 1];
            u[6 * i] = a * x + b * y;
            u[6 * i + 1] = c * x + d * y;
        }
        u
    }

    /// Scatter an entry's local displacements into the union layout.
    fn place_in_union(
        slots: [usize; 3],
        u_local: &Vec18,
        u_union: &mut SMatrix<f64, { 6 * SMOOTHED_UNION_NODES }, 1>,
    ) {
        for local_node in 0..3 {
            for dof in 0..6 {
                u_union[6 * slots[local_node] + dof] = u_local[6 * local_node + dof];
            }
        }
    }

    #[test]
    fn the_union_stiffness_reduces_to_the_element_with_the_coupling_active() {
        // The isotropic reduction test cannot see the membrane-bending coupling,
        // because cb_coupling is identically zero for an isotropic material.
        // This one switches the coupling on, so the union treatment of the
        // coupling's two cross terms is actually exercised.
        let mut shell =
            IsotropicMaterial::new(2.0e11, 0.3, 7800.0).constitutive(0.01, 5.0 / 6.0);
        shell.cb_coupling = SMatrix::<f64, 3, 3>::identity() * 1.0e6;
        let coords: [f64; 9] = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0];
        let pre = Mitc3Precomputed::new(&coords, shell, 0.01, 1.0);

        let frames = [triangle_frame(&pre)];
        let neighbours = [[None, None, None]];
        let operator = crate::elements::smoothing::smoothed_membrane_strain(&frames, &neighbours);
        let entries = [Some(&pre), None, None, None];
        let slots = [[0usize, 1, 2], [3, 4, 5], [3, 4, 5], [3, 4, 5]];
        let bm_union = smoothed_membrane_b(&pre, &entries, &slots, &operator[0].weights);

        let union = compute_ke_union_smoothed(&pre, &bm_union);
        let own = compute_ke_local(&pre);

        let top_left = union.fixed_view::<18, 18>(0, 0).into_owned();
        let difference = (top_left - own).norm() / own.norm();
        assert!(
            difference < 1e-12,
            "with the coupling active the union stiffness must still reduce to the element, \
             relative difference = {difference:.3e}"
        );
    }

    #[test]
    fn the_union_stiffness_reduces_to_the_element_without_neighbours() {
        // With a membrane operator whose first 18 columns are the element's own
        // b_membrane and whose remaining columns are zero - exactly what the
        // boundary rule produces for a triangle with no neighbours - the union
        // stiffness must reproduce compute_ke_local in its top-left block.  This
        // is the property that makes the smoothed path a strict extension of the
        // 2014 MITC3+ rather than a replacement, and it covers the drilling term,
        // the bubble condensation and the coupling's two cross terms at once.
        let pre = make_pre();
        let frames = [triangle_frame(&pre)];
        let neighbours = [[None, None, None]];
        let operator = crate::elements::smoothing::smoothed_membrane_strain(&frames, &neighbours);
        let entries = [Some(&pre), None, None, None];
        let slots = [[0usize, 1, 2], [3, 4, 5], [3, 4, 5], [3, 4, 5]];
        let bm_union = smoothed_membrane_b(&pre, &entries, &slots, &operator[0].weights);

        let union = compute_ke_union_smoothed(&pre, &bm_union);
        // Both sides in the target's local DOFs: the union assembly is local, and
        // transform_union_to_global does the rotation for the assembled system.
        let own = compute_ke_local(&pre);

        let top_left = union.fixed_view::<18, 18>(0, 0).into_owned();
        let difference = (top_left - own).norm() / own.norm();
        // A relative tolerance: the union path performs the same arithmetic in a
        // different order and on wider matrices, so the two agree to round-off
        // rather than bit for bit.  The stiffness norm is of the order of 1e9, so
        // an absolute threshold here would be measuring nothing.
        assert!(
            difference < 1e-12,
            "the union stiffness must reduce to the element, relative difference = {difference:.3e}"
        );

        // The unused neighbour slots must stay uncoupled.
        let coupling = union.fixed_view::<18, 18>(0, 18).into_owned();
        assert!(
            coupling.norm() < 1e-12 * own.norm(),
            "unexpected neighbour coupling = {:.3e}",
            coupling.norm()
        );
    }

    #[test]
    fn default_membrane_path_is_the_un_smoothed_one() {
        // Passing the element's own membrane operator at every Gauss point must
        // reproduce compute_ke_local exactly.  This is what keeps the MITC3+ of
        // Lee, Lee & Bathe 2014 available while the smoothed field is added.
        let pre = make_pre();
        let bm = b_membrane(&pre.dh);
        let with = compute_ke_local_with_membrane(&pre, &[bm; N_GAUSS]);
        let without = compute_ke_local(&pre);
        let difference = (with - without).norm();
        assert!(
            difference < 1e-15,
            "the un-smoothed path must be unchanged, difference = {difference:.3e}"
        );
    }

    #[test]
    fn a_boundary_triangle_reproduces_its_own_membrane_operator() {
        // With no neighbours the boundary rule makes every pairwise strain the
        // element's own, so the smoothed operator must equal b_membrane in the
        // target's columns and put nothing on the neighbour slots.
        let pre = make_pre();
        let frames = [triangle_frame(&pre)];
        let neighbours = [[None, None, None]];
        let operator = crate::elements::smoothing::smoothed_membrane_strain(&frames, &neighbours);

        let entries = [Some(&pre), None, None, None];
        let slots = [[0usize, 1, 2], [3, 4, 5], [3, 4, 5], [3, 4, 5]];
        let smoothed = smoothed_membrane_b(&pre, &entries, &slots, &operator[0].weights);

        let bm = b_membrane(&pre.dh);
        for gp in 0..N_GAUSS {
            let own = smoothed[gp].fixed_columns::<18>(0).into_owned();
            assert!(
                (own - bm).norm() < 1e-15,
                "Gauss point {gp}: own columns differ by {:.3e}",
                (own - bm).norm()
            );
            let others = smoothed[gp].fixed_columns::<18>(18).into_owned();
            assert!(
                others.norm() < 1e-15,
                "Gauss point {gp}: neighbour block should be zero, got {:.3e}",
                others.norm()
            );
        }
    }

    #[test]
    fn the_smoothed_field_passes_the_membrane_patch_test() {
        // A constant strain field must survive the smoothing: each element's
        // smoothed operator, applied to that field, must return the same strain.
        // This exercises the covariant transforms of Eq. (15) and the assignment
        // of Eq. (18), which are the parts that can silently scale or rotate the
        // field.
        let target = make_pre();
        let other = make_pre();
        let frames = [triangle_frame(&target), triangle_frame(&other)];
        let neighbours = [[Some(1), Some(1), Some(1)], [Some(0), None, None]];
        let operator = crate::elements::smoothing::smoothed_membrane_strain(&frames, &neighbours);

        let entries = [Some(&target), Some(&other), Some(&other), Some(&other)];
        let slots = [[0usize, 1, 2], [3, 1, 2], [3, 1, 2], [3, 1, 2]];
        let smoothed = smoothed_membrane_b(&target, &entries, &slots, &operator[0].weights);

        let (a, b, c, d) = (1.0e-3, -4.0e-4, 2.0e-4, 7.0e-4);
        let expected = Vector3::new(a, d, b + c);
        let u_local = linear_field(&target, a, b, c, d);

        let mut u_union = SMatrix::<f64, { 6 * SMOOTHED_UNION_NODES }, 1>::zeros();
        place_in_union(slots[0], &u_local, &mut u_union);
        place_in_union(slots[1], &u_local, &mut u_union);
        place_in_union(slots[2], &u_local, &mut u_union);
        place_in_union(slots[3], &u_local, &mut u_union);

        for gp in 0..N_GAUSS {
            let strain = smoothed[gp] * u_union;
            let error = (strain - expected).norm() / expected.norm();
            assert!(
                error < 1e-12,
                "Gauss point {gp}: smoothed strain {strain:?} != {expected:?} (rel {error:.3e})"
            );
        }
    }

    /// Build a flat triangle from three global points, with the `make_pre` material.
    fn pre_from_points(points: [[f64; 3]; 3]) -> Mitc3Precomputed {
        let thickness = 0.01_f64;
        let mat = IsotropicMaterial::new(2.0e11, 0.3, 7800.0);
        let shell = mat.constitutive(thickness, 5.0 / 6.0);
        let mut coords = [0.0f64; 9];
        for (i, p) in points.iter().enumerate() {
            coords[3 * i] = p[0];
            coords[3 * i + 1] = p[1];
            coords[3 * i + 2] = p[2];
        }
        Mitc3Precomputed::new(&coords, shell, thickness, 1.0)
    }

    #[test]
    fn the_smoothed_patch_test_holds_across_rotated_in_plane_frames() {
        // Issue #2: Eq. (15) must carry the relative frame between the target and
        // its neighbour, not just the two Jacobians.  The target is the unit right
        // triangle in the XY plane; the neighbour shares the target's edge 2 (C-A)
        // and is rotated 90 degrees in-plane, so its local axes are (0,-1,0),
        // (1,0,0), (0,0,1).  A constant global displacement gradient is the
        // independent reference: every Gauss point of the smoothed operator must
        // return the target's own constant strain, whichever neighbour it averages
        // in.  Before the fix the two transforms cancelled and this failed.
        let target = pre_from_points([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]);
        // Neighbour across the target's local edge 2 (C -> A): nodes C, A, D.
        let neighbour = pre_from_points([[0.0, 1.0, 0.0], [0.0, 0.0, 0.0], [0.5, 0.5, 0.0]]);

        let frames = [triangle_frame(&target), triangle_frame(&neighbour)];
        let neighbours = [[None, None, Some(1)], [None, None, None]];
        let operator = crate::elements::smoothing::smoothed_membrane_strain(&frames, &neighbours);

        // Neighbour local node 0 = C -> target local 2, node 1 = A -> target local
        // 0, node 2 = D (unique) -> union slot 5.
        let entries = [Some(&target), None, None, Some(&neighbour)];
        let slots = [[0usize, 1, 2], [3, 4, 5], [3, 4, 5], [2, 0, 5]];
        let smoothed = smoothed_membrane_b(&target, &entries, &slots, &operator[0].weights);

        // Constant global displacement gradient H = sym + skew; the membrane strain
        // is its symmetric part.
        let h = Matrix3::new(1.0e-3, 4.0e-4, 0.0, -2.0e-4, -3.0e-4, 0.0, 0.0, 0.0, 0.0);
        let expected = Vector3::new(1.0e-3, -3.0e-4, 4.0e-4 - 2.0e-4);

        // Target frame is the identity, so its local displacement is global.  The
        // neighbour's unique node carries neighbour-local components.
        let target_nodes = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        let unique_node = Vector3::new(0.5, 0.5, 0.0);

        let mut u_union = SMatrix::<f64, { 6 * SMOOTHED_UNION_NODES }, 1>::zeros();
        for (i, node) in target_nodes.iter().enumerate() {
            let u = h * Vector3::new(node[0], node[1], node[2]);
            for d in 0..3 {
                u_union[6 * i + d] = u[d];
            }
        }
        let u_local = neighbour.t3 * (h * unique_node);
        for d in 0..3 {
            u_union[6 * 5 + d] = u_local[d];
        }

        for gp in 0..N_GAUSS {
            let strain = smoothed[gp] * u_union;
            let error = (strain - expected).norm() / expected.norm();
            assert!(
                error < 1e-9,
                "Gauss point {gp}: smoothed strain {strain:?} != {expected:?} (rel {error:.3e})"
            );
        }
    }

    // ------------------------------------------------------------------
    // Nonlinear path: objectivity and tangent consistency
    // ------------------------------------------------------------------

    /// Objectivity bound, relative to the force of a 0.1 % stretch. Round-off of the membrane
    /// term (`eps |C| h` against `1e-3 |C| h`) is about 1e-12.
    const TOL_OBJECTIVITY: f64 = 1e-11;

    const FLAT_TRI: [f64; 9] = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.3, 0.8, 0.0];
    const TILTED_TRI: [f64; 9] = [0.1, 0.0, 0.2, 1.1, 0.1, 0.4, 0.3, 0.9, 0.5];

    /// Triangles under test: flat and tilted, with and without membrane-bending coupling.
    fn nonlinear_cases() -> Vec<(&'static str, [f64; 9], Mitc3Precomputed)> {
        let h = 0.01;
        let iso = IsotropicMaterial::new(70.0e9, 0.3, 2700.0).constitutive(h, 5.0 / 6.0);
        let mut coupled = iso.clone();
        // Unsymmetric section, anisotropic coupling; stays positive definite.
        coupled.cb_coupling = Matrix3::new(1.0, 0.2, 0.1, 0.2, -0.5, 0.05, 0.1, 0.05, 0.3)
            * (iso.cm[(0, 0)] * h / 10.0);
        let mut out = Vec::new();
        for (name, c) in [("flat", FLAT_TRI), ("tilted", TILTED_TRI)] {
            out.push((name, c, Mitc3Precomputed::new(&c, iso.clone(), h, 1.0)));
            out.push((name, c, Mitc3Precomputed::new(&c, coupled.clone(), h, 1.0)));
        }
        out
    }

    fn stretch_force(pre: &Mitc3Precomputed, c: &[f64; 9]) -> f64 {
        let mut u = Vec18::zeros();
        for i in 0..3 {
            for k in 0..3 {
                u[6 * i + k] = 1.0e-3 * c[3 * i + k];
            }
        }
        compute_fint_global(pre, &u, true).norm()
    }

    /// Rotation axes, in global components: the two in-plane ones, the normal, one oblique.
    fn rotation_axes(pre: &Mitc3Precomputed) -> [Vector3<f64>; 4] {
        let to_global = pre.t3.transpose();
        [
            to_global * Vector3::x(),
            to_global * Vector3::y(),
            to_global * Vector3::z(),
            to_global * Vector3::new(1.0, 2.0, -1.0).normalize(),
        ]
    }

    /// The motion `x -> Q (X + u)`, `R_i -> Q R_i` of a state `u`.
    fn superpose_rotation(c: &[f64; 9], u: &Vec18, q: &Rotation3<f64>) -> Vec18 {
        let mut out = Vec18::zeros();
        for i in 0..3 {
            let x0 = Vector3::new(c[3 * i], c[3 * i + 1], c[3 * i + 2]);
            let ui: Vector3<f64> = u.fixed_rows::<3>(6 * i).into_owned();
            let ri = Rotation3::from_scaled_axis(u.fixed_rows::<3>(6 * i + 3).into_owned());
            out.fixed_rows_mut::<3>(6 * i).copy_from(&(q * (x0 + ui) - x0));
            out.fixed_rows_mut::<3>(6 * i + 3).copy_from(&(q * ri).scaled_axis());
        }
        out
    }

    /// A strained state with different finite rotations at the three nodes.
    fn deformed_state() -> Vec18 {
        Vec18::from_column_slice(&[
            0.01, -0.02, 0.05, 0.30, -0.20, 0.10, //
            -0.03, 0.01, 0.12, 0.10, -0.45, 0.25, //
            0.02, 0.04, -0.08, 0.50, -0.10, -0.15,
        ])
    }

    #[test]
    fn nonlinear_rigid_rotation_gives_no_internal_force() {
        let mut worst = (0.0_f64, String::new());
        for (name, c, pre) in nonlinear_cases() {
            let scale = stretch_force(&pre, &c);
            for (k, axis) in rotation_axes(&pre).iter().enumerate() {
                for angle in [1.0e-3, 0.05, 0.2, 1.0, 2.5] {
                    let q = Rotation3::from_scaled_axis(axis * angle);
                    let u = superpose_rotation(&c, &Vec18::zeros(), &q);
                    let rel = compute_fint_global(&pre, &u, true).norm() / scale;
                    if rel > worst.0 {
                        worst = (rel, format!("{name}, axis {k}, {angle} rad"));
                    }
                }
            }
        }
        assert!(worst.0 < TOL_OBJECTIVITY, "false force {:.3e} at {}", worst.0, worst.1);
    }

    /// A rigid rotation superposed on a DEFORMED state only rotates the nodal forces. A rotation
    /// from rest leaves the curvature at zero, so it cannot see a non-objective bending term.
    #[test]
    fn nonlinear_force_rotates_with_a_deformed_element() {
        let mut worst = 0.0_f64;
        for (_, c, pre) in nonlinear_cases() {
            let u = deformed_state();
            let f = compute_fint_global(&pre, &u, true);
            for axis in rotation_axes(&pre) {
                let q = Rotation3::from_scaled_axis(axis * 0.7);
                let fq = compute_fint_global(&pre, &superpose_rotation(&c, &u, &q), true);
                for i in 0..3 {
                    let expected = q * f.fixed_rows::<3>(6 * i).into_owned();
                    let got = fq.fixed_rows::<3>(6 * i).into_owned();
                    worst = worst.max((got - expected).norm() / f.norm());
                }
            }
        }
        assert!(worst < TOL_OBJECTIVITY, "force is not objective: {worst:.3e}");
    }

    #[test]
    fn nonlinear_tangent_is_the_symmetric_derivative_of_the_force() {
        let mut large = deformed_state();
        large *= 3.0; // nodal rotations up to 1.6 rad
        for (name, c, pre) in nonlinear_cases() {
            let q = Rotation3::from_scaled_axis(Vector3::new(0.4, -0.3, 0.5));
            let rotated = superpose_rotation(&c, &deformed_state(), &q);
            for u in [Vec18::zeros(), deformed_state(), rotated, large] {
                let kt = compute_kt_global(&pre, &u);
                let mut fd = Mat18::zeros();
                let step = 1.0e-3;
                for j in 0..18 {
                    // Fourth-order central difference.
                    let f = |a: f64| {
                        let mut v = u;
                        v[j] += a * step;
                        compute_fint_global(&pre, &v, true)
                    };
                    let d = (8.0 * (f(1.0) - f(-1.0)) - (f(2.0) - f(-2.0))) / (12.0 * step);
                    fd.set_column(j, &d);
                }
                let err = (kt - fd).norm() / kt.norm();
                let asym = (fd - fd.transpose()).norm() / kt.norm();
                assert!(err < 1.0e-9, "{name}: tangent against differences {err:.3e}");
                assert!(asym < 1.0e-9, "{name}: derivative of the force is not symmetric {asym:.3e}");
            }
        }
    }

    #[test]
    fn nonlinear_path_linearizes_to_the_element_stiffness() {
        for (name, _, pre) in nonlinear_cases() {
            let k0 = compute_ke_global(&pre);
            let err = (compute_kt_global(&pre, &Vec18::zeros()) - k0).norm() / k0.norm();
            assert!(err < 1.0e-13, "{name}: K_T(0) against K_0 {err:.3e}");
        }
    }
}
