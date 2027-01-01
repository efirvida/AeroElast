"""Shell elements written from the papers alone, to find out where the package differs from the published values.

Nothing here comes from the Rust code. The meshes, loads and supports are those of
`tests/validation/benchmarks/test_ko2017_performance.py`; the element matrices are built below:

* quadrilateral: transverse shear of MITC4 (Dvorkin and Bathe 1984), membrane field of Ko, Lee and Bathe 2017 (Eq. 27; the same as
  MITC4 on a flat rectangle), and optionally the drilling strain of Ko, Bathe and Zhang 2025 (Eq. 18), measured about the normal at the
  centre of the element, as printed, or about the normal of the surface at each node;
* triangle: MITC3+ (Lee, Lee and Bathe 2014), with an optional penalty on the drilling rotation.

Run: scripts/aeroenv.sh python tools/independent_shell_elements.py [output.csv]      (about one minute on 8 cores)
"""

from __future__ import annotations

import csv
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import tests.validation.benchmarks.test_ko2017_performance as ko  # noqa: E402

XI, ETA = np.array([-1.0, 1.0, 1.0, -1.0]), np.array([-1.0, -1.0, 1.0, 1.0])
GAUSS = 1.0 / np.sqrt(3.0)
TRIANGLE_POINTS = ((1 / 6, 1 / 6), (2 / 3, 1 / 6), (1 / 6, 2 / 3))
TINY = 1e-7  # spring on a rotation that would otherwise be free, over E h^3


def unit(v):
    return v / np.linalg.norm(v)


def cross_from_rotation(v):
    """Matrix S with S theta = theta x v."""
    return np.array([[0, v[2], -v[1]], [-v[2], 0, v[0]], [v[1], -v[0], 0]])


def material(E, nu):
    C = np.zeros((5, 5))
    C[:2, :2] = E / (1 - nu**2) * np.array([[1, nu], [nu, 1]])
    C[2, 2] = C[3, 3] = C[4, 4] = E / 2 / (1 + nu)
    return C


def to_local(e, g_r, g_s, g_t):
    """Covariant tensor components to [xx, yy, 2xy, 2xz, 2yz] in axes along g_r and normal to g_r, g_s."""
    contravariant = np.linalg.inv(np.array([g_r, g_s, g_t])).T
    e1, e3 = unit(g_r), unit(np.cross(g_r, g_s))
    L = contravariant @ np.array([e1, np.cross(e3, e1), e3]).T
    c = np.einsum("ia,jb,ijk->abk", L, L, e)
    return np.array([c[0, 0], c[1, 1], 2 * c[0, 1], 2 * c[0, 2], 2 * c[1, 2]])


def tensor(rr=0.0, ss=0.0, rs=0.0, rt=0.0, st=0.0, size=24):
    e = np.zeros((3, 3, size))
    e[0, 0], e[1, 1] = rr, ss
    e[0, 1] = e[1, 0] = rs
    e[0, 2] = e[2, 0] = rt
    e[1, 2] = e[2, 1] = st
    return e


# --- quadrilateral ------------------------------------------------------------------------------------------------------


def bilinear(r, s):
    return 0.25 * (1 + r * XI) * (1 + s * ETA), 0.25 * XI * (1 + s * ETA), 0.25 * ETA * (1 + r * XI)


def quadrilateral(X, directors, surface_normals, h, E, nu, drill):
    """24 x 24 stiffness. `drill`: None, "element" or "node"."""

    def kinematics(r, s, t):
        N, N_r, N_s = bilinear(r, s)
        base = (
            N_r @ X + t * h / 2 * (N_r @ directors),
            N_s @ X + t * h / 2 * (N_s @ directors),
            h / 2 * (N @ directors),
        )
        U = np.zeros((3, 3, 24))
        for i in range(4):
            S, u, q = (
                h / 2 * cross_from_rotation(directors[i]),
                slice(6 * i, 6 * i + 3),
                slice(6 * i + 3, 6 * i + 6),
            )
            U[0][:, u], U[1][:, u] = N_r[i] * np.eye(3), N_s[i] * np.eye(3)
            U[0][:, q], U[1][:, q], U[2][:, q] = t * N_r[i] * S, t * N_s[i] * S, N[i] * S
        return *base, U

    def in_plane(r, s, t):
        g_r, g_s, _, U = kinematics(r, s, t)
        return np.array([g_r @ U[0], g_s @ U[1], 0.5 * (g_r @ U[1] + g_s @ U[0])])

    def transverse(r, s, t):
        g_r, g_s, g_t, U = kinematics(r, s, t)
        return 0.5 * (g_r @ U[2] + g_t @ U[0]), 0.5 * (g_s @ U[2] + g_t @ U[1])

    x_r, x_s, x_d = 0.25 * XI @ X, 0.25 * ETA @ X, 0.25 * (XI * ETA) @ X
    area = np.linalg.norm(np.cross(x_r, x_s))
    normal = np.cross(x_r, x_s) / area
    m_r, m_s = (
        np.cross(x_s, normal) / (x_r @ np.cross(x_s, normal)),
        np.cross(x_r, normal) / (x_s @ np.cross(x_r, normal)),
    )

    # Membrane field of Ko, Lee and Bathe (2017), Eq. 27
    c_r, c_s = x_d @ m_r, x_d @ m_s
    d = c_r**2 + c_s**2 - 1
    a, b = c_r * (c_r - 1) / 2 / d, c_r * (c_r + 1) / 2 / d
    c, k, f = c_s * (c_s - 1) / 2 / d, c_s * (c_s + 1) / 2 / d, 2 * c_r * c_s / d
    A, B, C_, D, E_ = (
        in_plane(0, 1, 0)[0],
        in_plane(0, -1, 0)[0],
        in_plane(1, 0, 0)[1],
        in_plane(-1, 0, 0)[1],
        in_plane(0, 0, 0)[2],
    )

    def membrane(r, s):
        return np.array([
            0.5 * (1 - 2 * a + s + 2 * a * s * s) * A + 0.5 * (1 - 2 * b - s + 2 * b * s * s) * B + (s * s - 1) * (c * C_ + k * D + f * E_),
            (r * r - 1) * (a * A + b * B + f * E_) + 0.5 * (1 - 2 * c + r + 2 * c * r * r) * C_ + 0.5 * (1 - 2 * k - r + 2 * k * r * r) * D,
            0.25 * (r + 4 * a * r * s) * A + 0.25 * (-r + 4 * b * r * s) * B + 0.25 * (s + 4 * c * r * s) * C_
            + 0.25 * (-s + 4 * k * r * s) * D + (1 + f * r * s) * E_,
        ])  # fmt: skip

    def drilling(r, s):
        """Ko, Bathe and Zhang (2025), Eq. 18: every edge bends in the plane by the difference of the drilling rotations of its ends."""
        e = np.zeros((3, 24))
        bubbles = (0, -s * (1 + r)), (-r * (1 + s), 0), (0, -s * (1 - r)), (-r * (1 - s), 0)
        for (i, j, r_mid, s_mid), (h_r, h_s) in zip(
            ((1, 2, 1, 0), (2, 3, 0, 1), (3, 0, -1, 0), (0, 1, 0, -1)), bubbles, strict=False
        ):
            edge = 0.125 * (X[i] - X[j])
            _, N_r, N_s = bilinear(r_mid, s_mid)
            along_r, along_s = -edge @ np.cross(N_r @ X, normal), edge @ np.cross(N_s @ X, normal)
            for node, sign in ((i, -1), (j, 1)):
                axis = normal if drill == "element" else surface_normals[node]
                q = slice(6 * node + 3, 6 * node + 6)
                e[0, q] += sign * h_r * along_r * axis
                e[1, q] -= sign * h_s * along_s * axis
                e[2, q] += 0.5 * sign * (h_s * along_r - h_r * along_s) * axis
        _, N_r, N_s = bilinear(r, s)
        return e * area / abs(np.cross(N_r @ X, N_s @ X) @ normal)

    C, K = material(E, nu), np.zeros((24, 24))
    for t in (-GAUSS, GAUSS):
        rt = transverse(0, 1, t)[0], transverse(0, -1, t)[0]
        st = transverse(1, 0, t)[1], transverse(-1, 0, t)[1]
        for r in (-GAUSS, GAUSS):
            for s in (-GAUSS, GAUSS):
                g_r, g_s, g_t, _ = kinematics(r, s, t)
                m = in_plane(r, s, t) - in_plane(r, s, 0) + membrane(r, s)
                shear = (
                    0.5 * ((1 + s) * rt[0] + (1 - s) * rt[1]),
                    0.5 * ((1 + r) * st[0] + (1 - r) * st[1]),
                )
                strain = to_local(tensor(*m, *shear), g_r, g_s, g_t)
                if drill:
                    strain = strain + to_local(tensor(*drilling(r, s)), x_r, x_s, normal * h / 2)
                K += strain.T @ C @ strain * abs(np.linalg.det(np.array([g_r, g_s, g_t])))
    for i in range(4):
        q = slice(6 * i + 3, 6 * i + 6)
        K[q, q] += TINY * E * h**3 * np.outer(surface_normals[i], surface_normals[i])
    return K


# --- triangle -----------------------------------------------------------------------------------------------------------


def triangle(X, directors, h, E, nu, penalty):
    """18 x 18 stiffness; `penalty` [N/m] multiplies the integral of ((dv/dx - du/dy)/2 - theta_z)^2."""
    V = np.vstack([directors, unit(directors.mean(0))])
    size = 21  # three nodes with six degrees of freedom, and the rotation of the bubble

    def kinematics(r, s, t):
        N, N_r, N_s = (
            np.array([1 - r - s, r, s]),
            np.array([-1.0, 1.0, 0.0]),
            np.array([-1.0, 0.0, 1.0]),
        )
        bubble = np.array(
            [27 * r * s * (1 - r - s), 27 * s * (1 - 2 * r - s), 27 * r * (1 - r - 2 * s)]
        )
        F, F_r, F_s = (np.append(n - q / 3, q) for n, q in zip((N, N_r, N_s), bubble, strict=False))
        base = (
            N_r @ X + t * h / 2 * (N_r @ directors),
            N_s @ X + t * h / 2 * (N_s @ directors),
            h / 2 * (N @ directors),
        )
        U = np.zeros((3, 3, size))
        for i in range(4):
            S = h / 2 * cross_from_rotation(V[i])
            q = slice(6 * i + 3, 6 * i + 6) if i < 3 else slice(18, 21)
            if i < 3:
                U[0][:, 6 * i : 6 * i + 3], U[1][:, 6 * i : 6 * i + 3] = (
                    N_r[i] * np.eye(3),
                    N_s[i] * np.eye(3),
                )
            U[0][:, q], U[1][:, q], U[2][:, q] = t * F_r[i] * S, t * F_s[i] * S, F[i] * S
        return *base, U

    def transverse(r, s, t):
        g_r, g_s, g_t, U = kinematics(r, s, t)
        return 0.5 * (g_r @ U[2] + g_t @ U[0]), 0.5 * (g_s @ U[2] + g_t @ U[1])

    C, K, d = material(E, nu), np.zeros((size, size)), 1e-4
    tying = (
        (1 / 6, 2 / 3),
        (2 / 3, 1 / 6),
        (1 / 6, 1 / 6),
        (1 / 3 + d, 1 / 3 - 2 * d),
        (1 / 3 - 2 * d, 1 / 3 + d),
        (1 / 3 + d, 1 / 3 + d),
    )
    for t in (-GAUSS, GAUSS):
        A, B, C_, D, E_, F = (transverse(r, s, t) for r, s in tying)
        rt = 2 / 3 * (B[0] - 0.5 * B[1]) + 1 / 3 * (C_[0] + C_[1])
        st = 2 / 3 * (A[1] - 0.5 * A[0]) + 1 / 3 * (C_[0] + C_[1])
        twist = (F[0] - D[0]) - (F[1] - E_[1])
        for r, s in TRIANGLE_POINTS:
            g_r, g_s, g_t, U = kinematics(r, s, t)
            shear = rt + twist * (3 * s - 1) / 3, st + twist * (1 - 3 * r) / 3
            strain = to_local(
                tensor(g_r @ U[0], g_s @ U[1], 0.5 * (g_r @ U[1] + g_s @ U[0]), *shear, size=size),
                g_r,
                g_s,
                g_t,
            )
            K += strain.T @ C @ strain * np.linalg.det(np.array([g_r, g_s, g_t])) / 6
    for i in range(4):
        q = slice(6 * i + 3, 6 * i + 6) if i < 3 else slice(18, 21)
        K[q, q] += TINY * E * h**3 * np.outer(V[i], V[i])
    if penalty:
        g_r, g_s = X[1] - X[0], X[2] - X[0]
        normal, twice_area, e1 = (
            unit(np.cross(g_r, g_s)),
            np.linalg.norm(np.cross(g_r, g_s)),
            unit(g_r),
        )
        e2 = np.cross(normal, e1)
        gradients = np.linalg.solve(
            np.array([[g_r @ e1, g_r @ e2], [g_s @ e1, g_s @ e2]]),
            np.array([[-1, 1, 0.0], [-1, 0, 1.0]]),
        )
        for r, s in TRIANGLE_POINTS:
            b = np.zeros(size)
            for i, N in enumerate((1 - r - s, r, s)):
                b[6 * i : 6 * i + 3] = 0.5 * (gradients[0, i] * e2 - gradients[1, i] * e1)
                b[6 * i + 3 : 6 * i + 6] = -N * normal
            K += penalty * np.outer(b, b) * twice_area / 6
    return K[:18, :18] - K[:18, 18:] @ np.linalg.solve(K[18:, 18:], K[18:, :18])


# --- problems -----------------------------------------------------------------------------------------------------------


def problem(name, n, triangular):
    """Mesh, normals of the surface, load, supports, thickness, material and the quantity read, over its reference."""
    if name in ("roof", "cylinder"):
        roof = name == "roof"
        R, angle, h, mat, ref = (
            (25.0, 40.0, 0.25, ko.MAT_SC, 0.3024)
            if roof
            else (300.0, 90.0, 3.0, ko.MAT_CYL, 1.8248e-5)
        )
        mesh = ko._build_cylindrical_patch(
            radius=R,
            length=R,
            angle_deg=angle,
            nx=n,
            ny=n,
            triangular=triangular,
            other_diagonal=not roof,
        )
    elif name == "hemisphere":
        R, h, mat, ref = 10.0, 4e-3, ko.MAT_SPH, 9.3e-2
        shape = {"radius": R, "theta_min_deg": 18, "theta_max_deg": 90, "phi_max_deg": 90, "n": n}
        mesh = ko._build_sphere_patch(**shape, triangular=False)
        ko._distort_sphere_patch(mesh, **shape)
    else:
        h, mat, ref = 1e-4, ko.MAT_HP, 2.3856e-4
        mesh = ko._build_structured_mesh_xy(
            x0=-0.5,
            x1=0.5,
            y0=0,
            y1=0.5,
            nx=2 * n,
            ny=n,
            triangular=False,
            surface_z=ko._hp_surface,
        )

        def place(node, u, v):
            node.coords[:3] = u - 0.5, 0.5 * v, ko._hp_surface(u - 0.5, 0.5 * v)

        ko._remap_nodes(
            mesh,
            ko._oblique_grid(2 * n, n, bottom=-1, top=1),
            lambda q: (q.coords[0] + 0.5, 2 * q.coords[1]),
            place,
        )
    nodes = sorted(mesh.nodes, key=lambda q: q.id)
    index = {q.id: i for i, q in enumerate(nodes)}
    X = np.array([q.coords[:3] for q in nodes], float)
    at = lambda *p: index[ko._find_node_by_xyz(mesh, *p).id]  # noqa: E731
    F = np.zeros(6 * len(X))
    if name in ("roof", "cylinder"):
        normals = np.c_[X[:, :2] / R, 0 * X[:, 0]]
        if roof:
            F = ko._gravity_load(mesh, index, rho=360.0, g=1.0, thickness=h, dof=0)
            fixed, point = (
                ko._scordelis_fixed(mesh, index, length=R),
                at(R * np.cos(np.radians(40)), R * np.sin(np.radians(40)), 0.0),
            )
        else:
            F = ko._pinched_cylinder_load(mesh, index, radius=R)
            fixed, point = ko._pinched_cylinder_fixed(mesh, index, length=R), at(R, 0.0, 0.0)
        read = lambda u: abs(u[6 * point])  # noqa: E731
    elif name == "hemisphere":
        normals, fixed = X / R, ko._sphere_symmetry_fixed(mesh, index, fix_z_at_radius=R)
        p, q = at(R, 0, 0), at(0, R, 0)
        F[6 * p], F[6 * q + 1] = 1e-3, -1e-3
        read = lambda u: 0.5 * (abs(u[6 * p]) + abs(u[6 * q + 1]))  # noqa: E731
    else:
        normals = np.c_[2 * X[:, 0], -2 * X[:, 1], np.ones(len(X))]
        normals /= np.linalg.norm(normals, axis=1)[:, None]
        F = ko._gravity_load(mesh, index, rho=3.6, g=1.0, thickness=h)
        clamped, symmetric = (
            np.flatnonzero(abs(X[:, 0] + 0.5) < 1e-9),
            np.flatnonzero(abs(X[:, 1]) < 1e-9),
        )
        fixed = np.r_[
            (6 * clamped[:, None] + np.arange(6)).ravel(),
            (6 * symmetric[:, None] + np.array([1, 3, 5])).ravel(),
        ]
        point = at(0.5, 0.0, ko._hp_surface(0.5, 0.0))
        read = lambda u: abs(u[6 * point + 2])  # noqa: E731
    return (
        [[index[q.id] for q in e.nodes] for e in mesh.elements],
        X,
        normals,
        F,
        fixed,
        h,
        mat,
        lambda u: read(u) / ref,
    )


# Name: (drilling term, whether the elements share the normal of the surface as director)
QUADRILATERALS = {
    "no drilling term": (None, True),
    "drilling about the element normal": ("element", False),
    "drilling about the surface normal at the node": ("node", True),
}
# Name: (penalty from the material and the thickness, as above)
TRIANGLES = {
    "no penalty": (lambda mat, h: 0.0, True),
    "penalty 0.15 E h^2": (lambda mat, h: 0.15 * mat.E * h**2, False),
    "penalty 0.01 G h": (lambda mat, h: 0.01 * mat.E / 2 / (1 + mat.nu) * h, False),
}


# Ko et al. (2017), displacement over the reference with 4, 8 and 16 elements per side: regular roof and cylinder (Tables 8 and 10),
# distorted hemisphere with cut-out and distorted hyperbolic paraboloid at the smallest thickness (Tables 16 and 19).
PUBLISHED = {
    ("roof", "quadrilateral"): (1.048, 1.005, 0.9973),
    ("cylinder", "quadrilateral"): (0.3904, 0.7548, 0.9313),
    ("hemisphere", "quadrilateral"): (0.5502, 0.9048, 0.9736),
    ("paraboloid", "quadrilateral"): (0.5302, 0.8843, 0.9936),
    ("roof", "triangle"): (0.6695, 0.8577, 0.9550),
    ("cylinder", "triangle"): (0.4074, 0.7681, 0.9308),
}


def package_stiffness(connectivity, X, h, mat):
    assembler = ko.PyMeshAssembler(
        node_coords=X,
        connectivity=connectivity,
        elem_types=[len(c) for c in connectivity],
        materials=[ko._material_dict(mat, h)] * len(connectivity),
    )
    rows, cols, values = assembler.assemble_k()
    return coo_matrix((values, (rows, cols)), shape=(6 * len(X), 6 * len(X))).tocsr()


def solve(job):
    name, kind, variant, n = job
    connectivity, X, normals, F, fixed, h, mat, read = problem(name, n, kind == "triangle")
    record = dict(problem=name, element=kind, variant=variant, elements_per_side=n)
    free = np.setdiff1d(np.arange(len(F)), fixed)

    def displacement(K):
        u = np.zeros(len(F))
        u[free] = splu(K[free][:, free].tocsc()).solve(F[free])
        return round(float(read(u)), 4)

    if variant == "published":
        return record | dict(displacement=PUBLISHED[name, kind][(4, 8, 16).index(n)])
    if variant == "this code":
        return record | dict(displacement=displacement(package_stiffness(connectivity, X, h, mat)))
    rows, cols, values = [], [], []
    for c in connectivity:
        P = X[c]
        facet = (
            np.cross(P[1] - P[0], P[2] - P[0])
            if len(c) == 3
            else np.cross(P[2] - P[0], P[3] - P[1])
        )
        shared = normals[c] * np.sign(normals[c[0]] @ facet)
        if kind == "triangle":
            penalty, share = TRIANGLES[variant]
            K = triangle(
                P,
                shared if share else np.tile(unit(facet), (3, 1)),
                h,
                mat.E,
                mat.nu,
                penalty(mat, h),
            )
        else:
            drill, share = QUADRILATERALS[variant]
            own = np.array(
                [unit(np.cross(P[(i + 1) % 4] - P[i], P[i - 1] - P[i])) for i in range(4)]
            )
            K = quadrilateral(P, shared if share else own, shared, h, mat.E, mat.nu, drill)
        dofs = (6 * np.array(c)[:, None] + np.arange(6)).ravel()
        rows.append(np.repeat(dofs, len(dofs)))
        cols.append(np.tile(dofs, len(dofs)))
        values.append(K.ravel())
    K = coo_matrix(
        (np.concatenate(values), (np.concatenate(rows), np.concatenate(cols))),
        shape=(len(F), len(F)),
    ).tocsr()
    return record | dict(displacement=displacement(K))


def main():
    common = ("published", "this code")
    jobs = [
        (p, "quadrilateral", v, n)
        for p in ("roof", "cylinder", "hemisphere", "paraboloid")
        for v in (*common, *QUADRILATERALS)
        for n in (4, 8, 16)
    ]
    jobs += [
        (p, "triangle", v, n)
        for p in ("roof", "cylinder")
        for v in (*common, *TRIANGLES)
        for n in (4, 8, 16)
    ]
    with Pool(8) as pool:
        results = pool.map(solve, jobs, chunksize=1)
    for i in range(0, len(results), 3):
        r = results[i]
        print(
            f"{r['problem']:<11} {r['element']:<14} {r['variant']:<46}",
            *(f"{q['displacement']:.4f}" for q in results[i : i + 3]),
        )
    if len(sys.argv) > 1:
        with open(sys.argv[1], "w", newline="") as f:
            writer = csv.DictWriter(f, results[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(results)


if __name__ == "__main__":
    main()
