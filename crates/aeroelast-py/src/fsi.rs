//! FSI runner bindings — only compiled with the `fsi` feature.

use numpy::ndarray::{Array1, Array2};
use numpy::{IntoPyArray, PyArray1, PyArray2, PyReadonlyArray1};
use pyo3::prelude::*;

use crate::assembler::PyMeshAssembler;

// ============================================================================
// FSI binding — only compiled with feature "fsi"
// ============================================================================


#[pyfunction]
#[cfg(feature = "fsi")]
#[allow(clippy::too_many_arguments)]
pub(crate) fn run_linear_elastic_fsi(
    py: Python<'_>,
    // Stiffness matrix K (COO)
    k_rows: PyReadonlyArray1<i32>,
    k_cols: PyReadonlyArray1<i32>,
    k_vals: PyReadonlyArray1<f64>,
    // Mass matrix M (COO)
    m_rows: PyReadonlyArray1<i32>,
    m_cols: PyReadonlyArray1<i32>,
    m_vals: PyReadonlyArray1<f64>,
    // Damping matrix C (COO)
    c_rows: PyReadonlyArray1<i32>,
    c_cols: PyReadonlyArray1<i32>,
    c_vals: PyReadonlyArray1<f64>,
    // System size
    n_dofs: usize,
    // Newmark parameters
    beta: f64,
    gamma: f64,
    dt: f64,
    // Interface definition
    interface_coords: PyReadonlyArray1<f64>,
    interface_dofs: PyReadonlyArray1<usize>,
    mesh_dims: usize,
    // preCICE configuration
    participant_name: &str,
    config_file: &str,
    coupling_mesh: &str,
    write_data_name: &str,
    read_data_name: &str,
    ramp_time: f64,
    force_max: Option<f64>,
) -> PyResult<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>)> {
    use aeroelast_solvers::petsc::elasticity::dynamic_newmark::NewmarkStepper;
    use aeroelast_solvers::petsc::fsi::linear_elastic::{FsiConfig, LinearElasticFsiSolver};
    use pyo3::exceptions::PyRuntimeError;

    // Validate and extract array slices
    let kr = k_rows.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let kc = k_cols.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let kv = k_vals.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let mr = m_rows.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let mc = m_cols.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let mv = m_vals.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let cr = c_rows.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let cc = c_cols.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let cv = c_vals.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let icoords: Vec<f64> = interface_coords.as_slice()
        .map_err(|e| PyRuntimeError::new_err(e.to_string()))?.to_vec();
    let idofs: Vec<usize> = interface_dofs.as_slice()
        .map_err(|e| PyRuntimeError::new_err(e.to_string()))?.to_vec();

    // Owned String copies for the closure (cannot borrow &str across GIL release)
    let participant_name = participant_name.to_string();
    let config_file = config_file.to_string();
    let coupling_mesh = coupling_mesh.to_string();
    let write_data_name = write_data_name.to_string();
    let read_data_name = read_data_name.to_string();

    // Build the Newmark stepper — must happen before GIL release (PETSc init)
    let stepper = NewmarkStepper::new(
        kr, kc, kv,
        mr, mc, mv,
        cr, cc, cv,
        n_dofs, beta, gamma, dt,
    )
    .map_err(|e| PyRuntimeError::new_err(e.to_string()))?;

    let config = FsiConfig {
        participant_name,
        config_file,
        coupling_mesh,
        write_data: write_data_name,
        read_data: read_data_name,
        ramp_time,
        force_max,
    };

    let mut solver = LinearElasticFsiSolver::new(stepper, config, icoords, idofs, mesh_dims);

    let result = solver
        .run()
        .map_err(|e| PyRuntimeError::new_err(e.to_string()))?;

    Ok((
        result.u_final,
        result.v_final,
        result.a_final,
        result.times,
    ))
}


#[pyfunction]
#[cfg(feature = "fsi")]
#[allow(clippy::too_many_arguments)]
pub(crate) fn run_fsi_solver(
    py: Python<'_>,
    // Global stiffness K (COO)
    k_rows: PyReadonlyArray1<i32>,
    k_cols: PyReadonlyArray1<i32>,
    k_vals: PyReadonlyArray1<f64>,
    // Global consistent mass M (COO)
    m_rows: PyReadonlyArray1<i32>,
    m_cols: PyReadonlyArray1<i32>,
    m_vals: PyReadonlyArray1<f64>,
    // BC reduction
    free_dofs: PyReadonlyArray1<i32>,
    // Rayleigh damping
    eta_k: f64,
    eta_m: f64,
    // Newmark parameters
    beta: f64,
    gamma: f64,
    dt: f64,
    // Interface definition (global DOF numbering)
    interface_coords: PyReadonlyArray1<f64>,
    interface_dofs_global: PyReadonlyArray1<usize>,
    mesh_dims: usize,
    // preCICE configuration
    participant_name: &str,
    config_file: &str,
    coupling_mesh: &str,
    write_data_name: &str,
    read_data_name: &str,
    ramp_time: f64,
    force_max: Option<f64>,
    // Optional restart state (reduced DOF space)
    u0: Option<PyReadonlyArray1<f64>>,
    v0: Option<PyReadonlyArray1<f64>>,
    a0: Option<PyReadonlyArray1<f64>>,
    t0: f64,
    // Optional per-step callback: callable(t, time_step, dt, u_red, v_red, a_red)
    step_callback: Option<Py<PyAny>>,
) -> PyResult<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>)> {
    use aeroelast_solvers::petsc::fsi::linear_elastic::{
        FsiConfig, FsiInitialState, LinearElasticFsiSolver,
    };
    use aeroelast_solvers::petsc::fsi::setup;
    use pyo3::exceptions::PyRuntimeError;

    // Extract input slices.
    let kr = k_rows.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let kc = k_cols.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let kv = k_vals.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let mr = m_rows.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let mc = m_cols.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let mv = m_vals.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let fd = free_dofs.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let icoords: Vec<f64> = interface_coords
        .as_slice()
        .map_err(|e| PyRuntimeError::new_err(e.to_string()))?
        .to_vec();
    let idofs_global: Vec<usize> = interface_dofs_global
        .as_slice()
        .map_err(|e| PyRuntimeError::new_err(e.to_string()))?
        .to_vec();

    // ── 1. BC reduction ───────────────────────────────────────────────────────
    // K, lumped M (row sum of |M| by reduced row) and Rayleigh C on the free DOFs: one
    // implementation shared by every FSI binding (setup::reduce_system).
    let sys = setup::reduce_system(kr, kc, kv, mr, mc, mv, fd, eta_k, eta_m);

    // ── 5. Interface DOF remapping (global → reduced) ─────────────────────────
    let idofs_red: Vec<usize> = setup::remap_interface_dofs(&idofs_global, fd);

    // ── 6. Owned String copies (cannot borrow &str across potential GIL ops) ──
    let participant_name = participant_name.to_string();
    let config_file = config_file.to_string();
    let coupling_mesh = coupling_mesh.to_string();
    let write_data_name = write_data_name.to_string();
    let read_data_name = read_data_name.to_string();

    // ── 7. Build Newmark stepper ──────────────────────────────────────────────
    // K, M_expanded, and C all share K's reduced sparsity (sys.k_rows/k_cols).
    let stepper = setup::build_newmark_stepper(&sys, beta, gamma, dt)
    .map_err(|e| PyRuntimeError::new_err(e.to_string()))?;

    let config = FsiConfig {
        participant_name,
        config_file,
        coupling_mesh,
        write_data: write_data_name,
        read_data: read_data_name,
        ramp_time,
        force_max,
    };

    // ── 8. Optionally extract initial state for restart ───────────────────────
    let initial_state = if let (Some(u_arr), Some(v_arr), Some(a_arr)) = (u0, v0, a0) {
        let u = u_arr
            .as_slice()
            .map_err(|e| PyRuntimeError::new_err(e.to_string()))?
            .to_vec();
        let v = v_arr
            .as_slice()
            .map_err(|e| PyRuntimeError::new_err(e.to_string()))?
            .to_vec();
        let a = a_arr
            .as_slice()
            .map_err(|e| PyRuntimeError::new_err(e.to_string()))?
            .to_vec();
        Some(FsiInitialState { u, v, a, t: t0 })
    } else {
        None
    };

    // ── 9. Run solver ─────────────────────────────────────────────────────────
    let mut solver = {
        let s = LinearElasticFsiSolver::new(stepper, config, icoords, idofs_red, mesh_dims);
        let s = if let Some(state) = initial_state {
            s.with_initial_state(state)
        } else {
            s
        };
        if let Some(py_cb) = step_callback {
            s.with_step_callback(move |t, time_step, dt, u, v, a, force_mag, forces_iface| {
                Python::attach(|py| {
                    let u_arr = Array1::from(u.to_vec()).into_pyarray(py);
                    let v_arr = Array1::from(v.to_vec()).into_pyarray(py);
                    let a_arr = Array1::from(a.to_vec()).into_pyarray(py);
                    let fi_arr = Array1::from(forces_iface.to_vec()).into_pyarray(py);
                    py_cb
                        .call1(py, (t, time_step as u64, dt, u_arr, v_arr, a_arr, force_mag, fi_arr))
                        .map(|_| ())
                        .map_err(|e| {
                            aeroelast_solvers::petsc::fsi::linear_elastic::FsiError::CallbackError(
                                e.to_string(),
                            )
                        })
                })
            })
        } else {
            s
        }
    };

    let _ = py; // GIL is held; preCICE may release internally via C
    let result = solver
        .run()
        .map_err(|e| PyRuntimeError::new_err(e.to_string()))?;

    Ok((
        result.u_final,
        result.v_final,
        result.a_final,
        result.times,
    ))
}


#[pyfunction]
#[cfg(feature = "fsi")]
#[allow(clippy::too_many_arguments)]
pub(crate) fn run_stress_stiffened_fsi_solver(
    py: Python<'_>,
    // Stress-stiffening extras
    assembler: &PyMeshAssembler,
    n_full_dofs: usize,
    kg_update_interval: usize,
    // Global stiffness K (COO)
    k_rows: PyReadonlyArray1<i32>,
    k_cols: PyReadonlyArray1<i32>,
    k_vals: PyReadonlyArray1<f64>,
    // Global consistent mass M (COO)
    m_rows: PyReadonlyArray1<i32>,
    m_cols: PyReadonlyArray1<i32>,
    m_vals: PyReadonlyArray1<f64>,
    // BC reduction
    free_dofs: PyReadonlyArray1<i32>,
    // Rayleigh damping
    eta_k: f64,
    eta_m: f64,
    // Newmark parameters
    beta: f64,
    gamma: f64,
    dt: f64,
    // Interface definition (global DOF numbering)
    interface_coords: PyReadonlyArray1<f64>,
    interface_dofs_global: PyReadonlyArray1<usize>,
    mesh_dims: usize,
    // preCICE configuration
    participant_name: &str,
    config_file: &str,
    coupling_mesh: &str,
    write_data_name: &str,
    read_data_name: &str,
    velocity_write_data: Option<String>,
    ramp_time: f64,
    force_max: Option<f64>,
    // Optional restart state (reduced DOF space)
    u0: Option<PyReadonlyArray1<f64>>,
    v0: Option<PyReadonlyArray1<f64>>,
    a0: Option<PyReadonlyArray1<f64>>,
    t0: f64,
    // Optional per-step callback
    step_callback: Option<Py<PyAny>>,
) -> PyResult<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>)> {
    use aeroelast_solvers::petsc::fsi::linear_elastic::{FsiConfig, FsiInitialState};
    use aeroelast_solvers::petsc::fsi::stress_stiffened::StressStiffenedFsiSolver;
    use aeroelast_solvers::petsc::fsi::setup;
    use pyo3::exceptions::PyRuntimeError;

    let kr = k_rows.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let kc = k_cols.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let kv = k_vals.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let mr = m_rows.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let mc = m_cols.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let mv = m_vals.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let fd = free_dofs.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let icoords: Vec<f64> = interface_coords
        .as_slice()
        .map_err(|e| PyRuntimeError::new_err(e.to_string()))?
        .to_vec();
    let idofs_global: Vec<usize> = interface_dofs_global
        .as_slice()
        .map_err(|e| PyRuntimeError::new_err(e.to_string()))?
        .to_vec();

    // ── BC reduction ──────────────────────────────────────────────────────────
    // K, lumped M (row sum of |M| by reduced row) and Rayleigh C on the free DOFs: one
    // implementation shared by every FSI binding (setup::reduce_system).
    let sys = setup::reduce_system(kr, kc, kv, mr, mc, mv, fd, eta_k, eta_m);


    let idofs_red: Vec<usize> = setup::remap_interface_dofs(&idofs_global, fd);

    let participant_name = participant_name.to_string();
    let config_file = config_file.to_string();
    let coupling_mesh = coupling_mesh.to_string();
    let write_data_name = write_data_name.to_string();
    let read_data_name = read_data_name.to_string();

    let stepper = setup::build_newmark_stepper(&sys, beta, gamma, dt)
    .map_err(|e| PyRuntimeError::new_err(e.to_string()))?;

    let config = FsiConfig {
        participant_name,
        config_file,
        coupling_mesh,
        write_data: write_data_name,
        read_data: read_data_name,
        ramp_time,
        force_max,
    };

    let initial_state = if let (Some(u_arr), Some(v_arr), Some(a_arr)) = (u0, v0, a0) {
        let u = u_arr.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?.to_vec();
        let v = v_arr.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?.to_vec();
        let a = a_arr.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?.to_vec();
        Some(FsiInitialState { u, v, a, t: t0 })
    } else {
        None
    };

    // Clone the inner assembler (MeshAssembler: Clone) for the Rust solver.
    let rust_assembler = assembler.inner().clone();

    let mut solver = {
        let s = StressStiffenedFsiSolver::new(
            stepper,
            config,
            velocity_write_data,
            icoords,
            idofs_red,
            mesh_dims,
            rust_assembler,
            fd.to_vec(),
            n_full_dofs,
            kg_update_interval,
        );
        let s = if let Some(state) = initial_state { s.with_initial_state(state) } else { s };
        if let Some(py_cb) = step_callback {
            s.with_step_callback(move |t, time_step, dt, u, v, a, force_mag, forces_iface| {
                Python::attach(|py| {
                    let u_arr = Array1::from(u.to_vec()).into_pyarray(py);
                    let v_arr = Array1::from(v.to_vec()).into_pyarray(py);
                    let a_arr = Array1::from(a.to_vec()).into_pyarray(py);
                    let fi_arr = Array1::from(forces_iface.to_vec()).into_pyarray(py);
                    py_cb
                        .call1(py, (t, time_step as u64, dt, u_arr, v_arr, a_arr, force_mag, fi_arr))
                        .map(|_| ())
                        .map_err(|e| {
                            aeroelast_solvers::petsc::fsi::linear_elastic::FsiError::CallbackError(
                                e.to_string(),
                            )
                        })
                })
            })
        } else {
            s
        }
    };

    let _ = py;
    let result = solver
        .run()
        .map_err(|e| PyRuntimeError::new_err(e.to_string()))?;

    Ok((
        result.u_final,
        result.v_final,
        result.a_final,
        result.times,
    ))
}


#[pyfunction]
#[pyo3(signature = (
    assembler, n_full_dofs, kg_update_interval,
    rotation_axis, rotation_center,
    all_node_coords, all_node_masses,
    omega_mode, omega,
    omega_target, t_ramp, moment_of_inertia, shaft_torque,
    gravity, include_centrifugal, include_coriolis, include_euler,
    include_kg, include_ksp, ksp_omega_threshold,
    omega_rebuild_rel_high, omega_rebuild_rel_low,
    kg_use_deformed_coords, kg_deflection_rebuild_rel_high, kg_deflection_rebuild_rel_low,
    dofs_per_node, fluid_density, flow_velocity, rotor_radius,
    k_rows, k_cols, k_vals,
    m_rows, m_cols, m_vals,
    free_dofs,
    eta_k, eta_m,
    beta, gamma, dt,
    interface_coords, interface_dofs_global, mesh_dims,
    participant_name, config_file, coupling_mesh,
    write_data_name, read_data_name, ramp_time, force_max,
    omega_mesh_name, omega_write_data, omega_vertex_coord,
    u0, v0, a0, t0, theta0,
    restart_omega, restart_alpha, restart_ramp_completed, restart_current_time,
    kg0_rows, kg0_cols, kg0_vals,
    step_callback,
    use_corotational_kt=false,
    kt_coro_update_freq=1,
    velocity_write_data=None
))]
#[cfg(feature = "fsi")]
#[allow(clippy::too_many_arguments)]
pub(crate) fn run_rotor_fsi_solver(
    py: Python<'_>,
    // ── Optional assembler (K_G) ──────────────────────────────────────────────
    assembler: Option<&PyMeshAssembler>,
    n_full_dofs: usize,
    kg_update_interval: usize,
    // ── Rotor geometry ────────────────────────────────────────────────────────
    rotation_axis: Vec<f64>,
    rotation_center: Vec<f64>,
    // ── All-node data (full structural mesh, rotating frame) ──────────────────
    all_node_coords: PyReadonlyArray1<f64>,
    all_node_masses: PyReadonlyArray1<f64>,
    // ── Angular-velocity provider ─────────────────────────────────────────────
    omega_mode: &str,
    omega: f64,
    omega_target: Option<f64>,
    t_ramp: Option<f64>,
    moment_of_inertia: Option<f64>,
    shaft_torque: Option<f64>,
    // ── Inertial forces ───────────────────────────────────────────────────────
    gravity: Vec<f64>,
    include_centrifugal: bool,
    include_coriolis: bool,
    include_euler: bool,
    // ── Stiffness updates ─────────────────────────────────────────────────────
    include_kg: bool,
    include_ksp: bool,
    ksp_omega_threshold: f64,
    omega_rebuild_rel_high: f64,
    omega_rebuild_rel_low: f64,
    // ── K_G(u) — Nivel 2 deformed-coords K_G ──────────────────────────────────
    kg_use_deformed_coords: bool,
    kg_deflection_rebuild_rel_high: f64,
    kg_deflection_rebuild_rel_low: f64,
    // ── DOF layout ────────────────────────────────────────────────────────────
    dofs_per_node: usize,
    // ── Performance coefficients ──────────────────────────────────────────────
    fluid_density: f64,
    flow_velocity: f64,
    rotor_radius: f64,
    // ── Global stiffness K (COO) ──────────────────────────────────────────────
    k_rows: PyReadonlyArray1<i32>,
    k_cols: PyReadonlyArray1<i32>,
    k_vals: PyReadonlyArray1<f64>,
    // ── Global consistent mass M (COO) ────────────────────────────────────────
    m_rows: PyReadonlyArray1<i32>,
    m_cols: PyReadonlyArray1<i32>,
    m_vals: PyReadonlyArray1<f64>,
    // ── BC reduction ──────────────────────────────────────────────────────────
    free_dofs: PyReadonlyArray1<i32>,
    // ── Rayleigh damping ──────────────────────────────────────────────────────
    eta_k: f64,
    eta_m: f64,
    // ── Newmark parameters ────────────────────────────────────────────────────
    beta: f64,
    gamma: f64,
    dt: f64,
    // ── Interface (global DOF numbering) ──────────────────────────────────────
    interface_coords: PyReadonlyArray1<f64>,
    interface_dofs_global: PyReadonlyArray1<usize>,
    mesh_dims: usize,
    // ── preCICE configuration ─────────────────────────────────────────────────
    participant_name: &str,
    config_file: &str,
    coupling_mesh: &str,
    write_data_name: &str,
    read_data_name: &str,
    ramp_time: f64,
    force_max: Option<f64>,
    // ── Optional GlobalSolidMesh for ω communication ──────────────────────────
    omega_mesh_name: Option<String>,
    omega_write_data: Option<String>,
    omega_vertex_coord: Option<Vec<f64>>,
    // ── Optional restart state (reduced DOF space) ────────────────────────────
    u0: Option<PyReadonlyArray1<f64>>,
    v0: Option<PyReadonlyArray1<f64>>,
    a0: Option<PyReadonlyArray1<f64>>,
    t0: f64,
    theta0: f64,
    restart_omega: Option<f64>,
    restart_alpha: Option<f64>,
    restart_ramp_completed: Option<bool>,
    restart_current_time: Option<f64>,
    // ── Initial geometric stiffness K_G (centrifugal prestress, full DOF space) ─
    kg0_rows: Option<PyReadonlyArray1<i64>>,
    kg0_cols: Option<PyReadonlyArray1<i64>>,
    kg0_vals: Option<PyReadonlyArray1<f64>>,
    // ── Optional per-step callback ────────────────────────────────────────────
    step_callback: Option<Py<PyAny>>,
    // ── Optional corotational K_T wiring (backward-compatible defaults) ──────
    use_corotational_kt: bool,
    kt_coro_update_freq: u32,
    // ── Optional interface velocity write (data name; None = not written) ────
    velocity_write_data: Option<String>,
) -> PyResult<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>)> {
    use aeroelast_solvers::petsc::fsi::linear_elastic::{FsiConfig, FsiInitialState};
    use aeroelast_solvers::petsc::fsi::rotor_fsi::{RotorFsiConfig, RotorFsiSolver};
    use aeroelast_solvers::petsc::fsi::rotor_physics::OmegaProvider;
    use aeroelast_solvers::petsc::fsi::setup;
    use pyo3::exceptions::PyRuntimeError;
    use pyo3::exceptions::PyValueError;

    let kr = k_rows.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let kc = k_cols.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let kv = k_vals.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let mr = m_rows.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let mc = m_cols.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let mv = m_vals.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let fd = free_dofs.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let icoords: Vec<f64> = interface_coords
        .as_slice()
        .map_err(|e| PyRuntimeError::new_err(e.to_string()))?
        .to_vec();
    let idofs_global: Vec<usize> = interface_dofs_global
        .as_slice()
        .map_err(|e| PyRuntimeError::new_err(e.to_string()))?
        .to_vec();
    let node_coords: Vec<f64> = all_node_coords
        .as_slice()
        .map_err(|e| PyRuntimeError::new_err(e.to_string()))?
        .to_vec();
    let node_masses: Vec<f64> = all_node_masses
        .as_slice()
        .map_err(|e| PyRuntimeError::new_err(e.to_string()))?
        .to_vec();

    // ── Validate geometry vectors ─────────────────────────────────────────────
    if rotation_axis.len() != 3 || rotation_center.len() != 3 {
        return Err(PyValueError::new_err(
            "rotation_axis and rotation_center must have length 3",
        ));
    }
    if gravity.len() != 3 {
        return Err(PyValueError::new_err("gravity must have length 3"));
    }

    // ── BC reduction ──────────────────────────────────────────────────────────
    // K, lumped M (row sum of |M| by reduced row) and Rayleigh C on the free DOFs: one
    // implementation shared by every FSI binding (setup::reduce_system).
    let sys = setup::reduce_system(kr, kc, kv, mr, mc, mv, fd, eta_k, eta_m);

    let idofs_red: Vec<usize> = setup::remap_interface_dofs(&idofs_global, fd);

    // ── m_lumped_full: lump M COO over the full (unreduced) DOF space ─────────
    let m_lumped_full = setup::lump_full_mass_diag(mr, mv, n_full_dofs);

    // ── Build OmegaProvider ───────────────────────────────────────────────────
    let omega_provider = match omega_mode {
        "constant" => OmegaProvider::Constant { omega },
        "ramped" => OmegaProvider::Ramped {
            omega_target: omega_target.ok_or_else(|| {
                PyValueError::new_err("omega_mode='ramped' requires omega_target")
            })?,
            t_ramp: t_ramp.ok_or_else(|| {
                PyValueError::new_err("omega_mode='ramped' requires t_ramp")
            })?,
        },
        "computed" => OmegaProvider::Computed {
            moment_of_inertia: moment_of_inertia.ok_or_else(|| {
                PyValueError::new_err("omega_mode='computed' requires moment_of_inertia")
            })?,
            shaft_torque: shaft_torque.unwrap_or(0.0),
            omega: restart_omega.unwrap_or(omega),
            alpha: restart_alpha.unwrap_or(0.0),
            alpha_prev: None,
        },
        "ramped_computed" => {
            let omega_target = omega_target.ok_or_else(|| {
                PyValueError::new_err("omega_mode='ramped_computed' requires omega_target")
            })?;
            let t_ramp = t_ramp.ok_or_else(|| {
                PyValueError::new_err("omega_mode='ramped_computed' requires t_ramp")
            })?;
            let current_time = restart_current_time.unwrap_or(t0);
            let ramp_completed =
                restart_ramp_completed.unwrap_or(current_time >= t_ramp - 1.0e-12);
            let omega_state = if ramp_completed {
                restart_omega.unwrap_or_else(|| if omega.abs() > 0.0 { omega } else { omega_target })
            } else if let Some(omega_restart) = restart_omega {
                omega_restart
            } else if current_time < t_ramp {
                omega_target * current_time / t_ramp
            } else {
                omega_target
            };
            let alpha_state = if ramp_completed {
                restart_alpha.unwrap_or(0.0)
            } else if current_time < t_ramp {
                omega_target / t_ramp
            } else {
                restart_alpha.unwrap_or(0.0)
            };

            OmegaProvider::RampedComputed {
                omega_target,
                t_ramp,
                moment_of_inertia: moment_of_inertia.ok_or_else(|| {
                PyValueError::new_err("omega_mode='ramped_computed' requires moment_of_inertia")
                })?,
                shaft_torque: shaft_torque.unwrap_or(0.0),
                omega: omega_state,
                alpha: alpha_state,
                alpha_prev: None,
                ramp_completed,
                current_time,
            }
        }
        other => {
            return Err(PyValueError::new_err(format!(
                "unknown omega_mode '{}'; expected 'constant', 'ramped', 'computed', or 'ramped_computed'",
                other
            )))
        }
    };

    // ── Geometry arrays ───────────────────────────────────────────────────────
    let axis: [f64; 3] = rotation_axis[..3]
        .try_into()
        .map_err(|_| PyValueError::new_err("rotation_axis must have exactly 3 elements"))?;
    let center: [f64; 3] = rotation_center[..3]
        .try_into()
        .map_err(|_| PyValueError::new_err("rotation_center must have exactly 3 elements"))?;
    let grav: [f64; 3] = gravity[..3]
        .try_into()
        .map_err(|_| PyValueError::new_err("gravity must have exactly 3 elements"))?;

    let omega_vertex_coord_arr: Option<[f64; 3]> = omega_vertex_coord
        .as_ref()
        .map(|v| {
            if v.len() != 3 {
                return Err(PyValueError::new_err("omega_vertex_coord must have length 3"));
            }
            Ok([v[0], v[1], v[2]])
        })
        .transpose()?;

    // ── preCICE strings ───────────────────────────────────────────────────────
    let participant_name = participant_name.to_string();
    let config_file = config_file.to_string();
    let coupling_mesh = coupling_mesh.to_string();
    let write_data_name = write_data_name.to_string();
    let read_data_name = read_data_name.to_string();

    // ── Newmark stepper ───────────────────────────────────────────────────────
    let mut stepper = setup::build_newmark_stepper(&sys, beta, gamma, dt)
    .map_err(|e| PyRuntimeError::new_err(e.to_string()))?;

    // ── Initial geometric stiffness (centrifugal prestress) ───────────────────
    if let (Some(kg0r), Some(kg0c), Some(kg0v)) = (kg0_rows, kg0_cols, kg0_vals) {
        let kg0r_s = kg0r.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
        let kg0c_s = kg0c.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
        let kg0v_s = kg0v.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
        let kg_coo_map = setup::build_kg_coo_map(kg0r_s, kg0c_s, fd, &sys.k_rows, &sys.k_cols);
        let kg0_red = setup::apply_kg_coo_map(&kg_coo_map, kg0v_s, sys.k_rows.len());
        stepper
            .set_initial_geometric_stiffness(&kg0_red)
            .map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    }

    // ── FSI base config ───────────────────────────────────────────────────────
    let fsi_config = FsiConfig {
        participant_name,
        config_file,
        coupling_mesh,
        write_data: write_data_name,
        read_data: read_data_name,
        ramp_time,
        force_max,
    };

    // ── Rotor FSI config ──────────────────────────────────────────────────────
    let config = RotorFsiConfig {
        fsi: fsi_config,
        rotation_axis: axis,
        rotation_center: center,
        gravity: grav,
        include_centrifugal,
        include_coriolis,
        include_euler,
        include_kg,
        kg_update_interval,
        use_corotational_kt,
        kt_coro_update_freq,
        include_ksp,
        ksp_omega_threshold,
        omega_rebuild_rel_high,
        omega_rebuild_rel_low,
        kg_use_deformed_coords,
        kg_deflection_rebuild_rel_high,
        kg_deflection_rebuild_rel_low,
        dofs_per_node,
        fluid_density,
        flow_velocity,
        rotor_radius,
        omega_mesh_name,
        omega_write_data,
        omega_vertex_coord: omega_vertex_coord_arr,
        velocity_write_data,
    };

    // ── Initial state ─────────────────────────────────────────────────────────
    let initial_state = if let (Some(u_arr), Some(v_arr), Some(a_arr)) = (u0, v0, a0) {
        let u = u_arr.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?.to_vec();
        let v = v_arr.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?.to_vec();
        let a = a_arr.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?.to_vec();
        Some(FsiInitialState { u, v, a, t: t0 })
    } else {
        None
    };

    // ── Build and configure solver ────────────────────────────────────────────
    let rust_assembler = assembler.map(|a| a.inner().clone());
    let mut solver = {
        let s = RotorFsiSolver::new(
            stepper,
            config,
            icoords,
            idofs_red,
            mesh_dims,
            omega_provider,
            node_coords,
            node_masses,
            m_lumped_full,
            sys.k_rows,
            sys.k_cols,
            fd.to_vec(),
            n_full_dofs,
            rust_assembler,
        );
        let s = if let Some(state) = initial_state {
            s.with_initial_state(state, theta0)
        } else {
            s
        };
        if let Some(py_cb) = step_callback {
            s.with_step_callback(move |t, step, dt, u, v, a, force_mag, forces_iface,
                                        omega, alpha, theta, tau_aero, perf, inertial| {
                Python::attach(|py| {
                    let u_arr = Array1::from(u.to_vec()).into_pyarray(py);
                    let v_arr = Array1::from(v.to_vec()).into_pyarray(py);
                    let a_arr = Array1::from(a.to_vec()).into_pyarray(py);
                    let fi_arr = Array1::from(forces_iface.to_vec()).into_pyarray(py);
                    // PyO3 tuple conversion is limited to 12 elements.
                    // Pack performance coefficients + inertial forces as a sub-tuple.
                    // Fix #5: inertial forces (centrifugal+Euler, rotating frame, per-node)
                    // are appended as the 6th element of the perf sub-tuple so that the
                    // outer 12-element call1 limit is not exceeded.
                    // Python callback receives:
                    //   (t, step, dt, u, v, a, force_mag, fi,
                    //    omega, alpha, theta, (tau_aero, ct, cp, cq, tsr, f_inertial))
                    let inertial_arr = Array1::from(inertial.to_vec()).into_pyarray(py);
                    let perf_tuple = (perf.ct, perf.cp, perf.cq, perf.tsr);
                    py_cb
                        .call1(
                            py,
                            (
                                t, step as u64, dt,
                                u_arr, v_arr, a_arr,
                                force_mag, fi_arr,
                                omega, alpha, theta,
                                (tau_aero, perf_tuple.0, perf_tuple.1, perf_tuple.2, perf_tuple.3,
                                 inertial_arr),
                            ),
                        )
                        .map(|_| ())
                        .map_err(|e| {
                            aeroelast_solvers::petsc::fsi::linear_elastic::FsiError::CallbackError(
                                e.to_string(),
                            )
                        })
                })
            })
        } else {
            s
        }
    };

    let _ = py;
    let result = solver
        .run()
        .map_err(|e| PyRuntimeError::new_err(e.to_string()))?;

    Ok((
        result.u_final,
        result.v_final,
        result.a_final,
        result.times,
    ))
}


#[pyfunction]
#[pyo3(signature = (
    assembler, rotation_axis, rotation_center,
    all_node_masses, omega_mode, omega,
    omega_target, t_ramp, moment_of_inertia, shaft_torque,
    gravity, include_reference_acceleration,
    k_update_interval, omega_rebuild_threshold, theta_rebuild_threshold,
    kg_use_deformed_coords, kg_deflection_rebuild_rel_high, kg_deflection_rebuild_rel_low,
    displacement_mode, dofs_per_node,
    fluid_density, flow_velocity, rotor_radius,
    k_rows, k_cols, k_vals,
    m_rows, m_cols, m_vals,
    free_dofs, eta_k, eta_m,
    beta, gamma, dt,
    interface_nodes, mesh_dims,
    participant_name, config_file, coupling_mesh,
    write_data_name, read_data_name, ramp_time, force_max,
    omega_mesh_name, omega_write_data, omega_vertex_coord,
    velocity_write_data,
    u0, v0, a0, t0, theta0,
    restart_omega, restart_alpha, restart_ramp_completed, restart_current_time,
    kg0_rows, kg0_cols, kg0_vals,
    step_callback,
    include_geometric_stiffness=None,
    include_spin_softening=true,
    ksp_omega_rebuild_high=0.005, ksp_omega_rebuild_low=0.003,
    kg_omega_rebuild_high=0.005, kg_omega_rebuild_low=0.003,
    use_corotational_kt=false, kt_coro_update_freq=1
))]
#[cfg(feature = "fsi")]
#[allow(clippy::too_many_arguments)]
pub(crate) fn run_inertial_rotor_fsi_solver(
    py: Python<'_>,
    // ── Assembler (required for K(θ) reassembly) ──────────────────────────────
    assembler: &PyMeshAssembler,
    // ── Rotor geometry ────────────────────────────────────────────────────────
    rotation_axis: Vec<f64>,
    rotation_center: Vec<f64>,
    // ── Nodal data (full structural mesh) ─────────────────────────────────────
    all_node_masses: PyReadonlyArray1<f64>,
    // ── Angular-velocity provider ─────────────────────────────────────────────
    omega_mode: &str,
    omega: f64,
    omega_target: Option<f64>,
    t_ramp: Option<f64>,
    moment_of_inertia: Option<f64>,
    shaft_torque: Option<f64>,
    // ── Inertial-frame physics ────────────────────────────────────────────────
    gravity: Vec<f64>,
    include_reference_acceleration: bool,
    // ── Stiffness reassembly ──────────────────────────────────────────────────
    k_update_interval: usize,
    omega_rebuild_threshold: f64,
    theta_rebuild_threshold: f64,
    // ── K_G(u) — Nivel 2 deformed-coords K_G ──────────────────────────────────
    kg_use_deformed_coords: bool,
    kg_deflection_rebuild_rel_high: f64,
    kg_deflection_rebuild_rel_low: f64,
    // ── Displacement mode ─────────────────────────────────────────────────────
    displacement_mode: &str,
    // ── DOF layout ────────────────────────────────────────────────────────────
    dofs_per_node: usize,
    // ── Performance coefficients ──────────────────────────────────────────────
    fluid_density: f64,
    flow_velocity: f64,
    rotor_radius: f64,
    // ── Global stiffness K (COO) ──────────────────────────────────────────────
    k_rows: PyReadonlyArray1<i32>,
    k_cols: PyReadonlyArray1<i32>,
    k_vals: PyReadonlyArray1<f64>,
    // ── Global consistent mass M (COO) ────────────────────────────────────────
    m_rows: PyReadonlyArray1<i32>,
    m_cols: PyReadonlyArray1<i32>,
    m_vals: PyReadonlyArray1<f64>,
    // ── BC reduction ──────────────────────────────────────────────────────────
    free_dofs: PyReadonlyArray1<i32>,
    // ── Rayleigh damping ──────────────────────────────────────────────────────
    eta_k: f64,
    eta_m: f64,
    // ── Newmark parameters ────────────────────────────────────────────────────
    beta: f64,
    gamma: f64,
    dt: f64,
    // ── Interface (global DOF numbering) ──────────────────────────────────────
    interface_nodes: PyReadonlyArray1<usize>,
    mesh_dims: usize,
    // ── preCICE configuration ─────────────────────────────────────────────────
    participant_name: &str,
    config_file: &str,
    coupling_mesh: &str,
    write_data_name: &str,
    read_data_name: &str,
    ramp_time: f64,
    force_max: Option<f64>,
    // ── Optional GlobalSolidMesh for ω communication ──────────────────────────
    omega_mesh_name: Option<String>,
    omega_write_data: Option<String>,
    omega_vertex_coord: Option<Vec<f64>>,
    // ── Optional nodal velocity write (aerodynamic damping) ───────────────────
    velocity_write_data: Option<String>,
    // ── Optional restart state (reduced DOF space) ────────────────────────────
    u0: Option<PyReadonlyArray1<f64>>,
    v0: Option<PyReadonlyArray1<f64>>,
    a0: Option<PyReadonlyArray1<f64>>,
    t0: f64,
    theta0: f64,
    restart_omega: Option<f64>,
    restart_alpha: Option<f64>,
    restart_ramp_completed: Option<bool>,
    restart_current_time: Option<f64>,
    // ── Optional K_G enable sentinel (deprecated — use include_geometric_stiffness) ──
    kg0_rows: Option<PyReadonlyArray1<i64>>,
    kg0_cols: Option<PyReadonlyArray1<i64>>,
    kg0_vals: Option<PyReadonlyArray1<f64>>,
    // ── Optional per-step callback ────────────────────────────────────────────
    step_callback: Option<Py<PyAny>>,
    // ── New keyword-only args with defaults (backward-compatible additions) ────
    include_geometric_stiffness: Option<bool>,
    include_spin_softening: bool,
    ksp_omega_rebuild_high: f64,
    ksp_omega_rebuild_low: f64,
    kg_omega_rebuild_high: f64,
    kg_omega_rebuild_low: f64,
    use_corotational_kt: bool,
    kt_coro_update_freq: u32,
) -> PyResult<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>)> {
    use aeroelast_solvers::petsc::fsi::linear_elastic::{FsiConfig, FsiInitialState};
    use aeroelast_solvers::petsc::fsi::rotor_inertial::{
        DisplacementMode, InertialRotorFsiConfig, InertialRotorFsiSolver,
    };
    use aeroelast_solvers::petsc::fsi::rotor_physics::OmegaProvider;
    use aeroelast_solvers::petsc::fsi::setup;
    use pyo3::exceptions::PyRuntimeError;
    use pyo3::exceptions::PyValueError;

    let kr = k_rows.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let kc = k_cols.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let kv = k_vals.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let mr = m_rows.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let mc = m_cols.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let mv = m_vals.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let fd = free_dofs.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let iface_nodes: Vec<usize> = interface_nodes
        .as_slice()
        .map_err(|e| PyRuntimeError::new_err(e.to_string()))?
        .to_vec();
    let node_masses: Vec<f64> = all_node_masses
        .as_slice()
        .map_err(|e| PyRuntimeError::new_err(e.to_string()))?
        .to_vec();

    // ── Validate geometry vectors ─────────────────────────────────────────────
    if rotation_axis.len() != 3 || rotation_center.len() != 3 {
        return Err(PyValueError::new_err(
            "rotation_axis and rotation_center must have length 3",
        ));
    }
    if gravity.len() != 3 {
        return Err(PyValueError::new_err("gravity must have length 3"));
    }

    // ── Parse displacement mode ───────────────────────────────────────────────
    let disp_mode = match displacement_mode {
        "elastic" => DisplacementMode::Elastic,
        "total" => DisplacementMode::Total,
        other => {
            return Err(PyValueError::new_err(format!(
                "unknown displacement_mode '{}'; expected 'elastic' or 'total'",
                other
            )))
        }
    };

    // ── BC reduction ──────────────────────────────────────────────────────────
    // K, lumped M (row sum of |M| by reduced row) and Rayleigh C on the free DOFs: one
    // implementation shared by every FSI binding (setup::reduce_system).
    let sys = setup::reduce_system(kr, kc, kv, mr, mc, mv, fd, eta_k, eta_m);
    let n_free = sys.n_free;

    // NOTE: k_coo_map is built later from the Rust assembler's own K sparsity
    // (after rust_assembler.assemble_k()), which is the authoritative source.
    // The Python-side COO (kr/kc as i32) was previously used here to build a
    // first map, but it was immediately shadowed → dead code, now removed.

    // ── Use full-mesh nodal masses provided by Python ─────────────────────────
    // The inertial solver computes F_ref on the full structural mesh, so it
    // needs one scalar mass per original node, including constrained nodes.
    // Re-deriving masses from the reduced diagonal would silently drop fixed
    // root nodes and break the n_nodes × 3 reference-acceleration layout.
    let masses = node_masses;

    // ── Build OmegaProvider ───────────────────────────────────────────────────
    let omega_provider = match omega_mode {
        "constant" => OmegaProvider::Constant { omega },
        "ramped" => OmegaProvider::Ramped {
            omega_target: omega_target.ok_or_else(|| {
                PyValueError::new_err("omega_mode='ramped' requires omega_target")
            })?,
            t_ramp: t_ramp.ok_or_else(|| {
                PyValueError::new_err("omega_mode='ramped' requires t_ramp")
            })?,
        },
        "computed" => OmegaProvider::Computed {
            moment_of_inertia: moment_of_inertia.ok_or_else(|| {
                PyValueError::new_err("omega_mode='computed' requires moment_of_inertia")
            })?,
            shaft_torque: shaft_torque.unwrap_or(0.0),
            omega: restart_omega.unwrap_or(omega),
            alpha: restart_alpha.unwrap_or(0.0),
            alpha_prev: None,
        },
        "ramped_computed" => {
            let omega_target = omega_target.ok_or_else(|| {
                PyValueError::new_err("omega_mode='ramped_computed' requires omega_target")
            })?;
            let t_ramp = t_ramp.ok_or_else(|| {
                PyValueError::new_err("omega_mode='ramped_computed' requires t_ramp")
            })?;
            let current_time = restart_current_time.unwrap_or(t0);
            let ramp_completed =
                restart_ramp_completed.unwrap_or(current_time >= t_ramp - 1.0e-12);
            let omega_state = if ramp_completed {
                restart_omega.unwrap_or_else(|| if omega.abs() > 0.0 { omega } else { omega_target })
            } else if let Some(omega_restart) = restart_omega {
                omega_restart
            } else if current_time < t_ramp {
                omega_target * current_time / t_ramp
            } else {
                omega_target
            };
            let alpha_state = if ramp_completed {
                restart_alpha.unwrap_or(0.0)
            } else if current_time < t_ramp {
                omega_target / t_ramp
            } else {
                restart_alpha.unwrap_or(0.0)
            };

            OmegaProvider::RampedComputed {
                omega_target,
                t_ramp,
                moment_of_inertia: moment_of_inertia.ok_or_else(|| {
                    PyValueError::new_err("omega_mode='ramped_computed' requires moment_of_inertia")
                })?,
                shaft_torque: shaft_torque.unwrap_or(0.0),
                omega: omega_state,
                alpha: alpha_state,
                alpha_prev: None,
                ramp_completed,
                current_time,
            }
        }
        other => {
            return Err(PyValueError::new_err(format!(
                "unknown omega_mode '{}'; expected 'constant', 'ramped', 'computed', or 'ramped_computed'",
                other
            )))
        }
    };

    // ── Geometry arrays ───────────────────────────────────────────────────────
    let axis: [f64; 3] = rotation_axis[..3]
        .try_into()
        .map_err(|_| PyValueError::new_err("rotation_axis must have exactly 3 elements"))?;
    let center: [f64; 3] = rotation_center[..3]
        .try_into()
        .map_err(|_| PyValueError::new_err("rotation_center must have exactly 3 elements"))?;
    let grav: [f64; 3] = gravity[..3]
        .try_into()
        .map_err(|_| PyValueError::new_err("gravity must have exactly 3 elements"))?;

    let omega_vertex_coord_arr: Option<[f64; 3]> = omega_vertex_coord
        .as_ref()
        .map(|v| {
            if v.len() != 3 {
                return Err(PyValueError::new_err("omega_vertex_coord must have length 3"));
            }
            Ok([v[0], v[1], v[2]])
        })
        .transpose()?;

    // ── preCICE strings ───────────────────────────────────────────────────────
    let participant_name = participant_name.to_string();
    let config_file = config_file.to_string();
    let coupling_mesh = coupling_mesh.to_string();
    let write_data_name = write_data_name.to_string();
    let read_data_name = read_data_name.to_string();

    // ── Newmark stepper ───────────────────────────────────────────────────────
    let mut stepper = setup::build_newmark_stepper(&sys, beta, gamma, dt)
    .map_err(|e| PyRuntimeError::new_err(e.to_string()))?;

    // ── Resolve include_geometric_stiffness (explicit arg overrides sentinel) ──
    let kg_sentinel_active = kg0_rows.is_some() || kg0_cols.is_some() || kg0_vals.is_some();
    let include_geometric_stiffness_resolved = match include_geometric_stiffness {
        Some(b) => b,
        None => {
            // Backward-compat shim: if any kg0_* sentinel was passed, treat as true.
            if kg_sentinel_active {
                log::warn!(
                    "run_inertial_rotor_fsi_solver: kg0_rows/cols/vals sentinel is deprecated. \
                     Pass `include_geometric_stiffness=True` explicitly instead."
                );
                true
            } else {
                false
            }
        }
    };

    // ── FSI base config ───────────────────────────────────────────────────────
    let fsi_config = FsiConfig {
        participant_name,
        config_file,
        coupling_mesh,
        write_data: write_data_name,
        read_data: read_data_name,
        ramp_time,
        force_max,
    };

    // ── Inertial Rotor FSI config ─────────────────────────────────────────────
    let config = InertialRotorFsiConfig {
        fsi: fsi_config,
        rotation_axis: axis,
        rotation_center: center,
        gravity: grav,
        include_reference_acceleration,
        include_geometric_stiffness: include_geometric_stiffness_resolved,
        include_spin_softening,
        ksp_omega_rebuild_high,
        ksp_omega_rebuild_low,
        kg_omega_rebuild_high,
        kg_omega_rebuild_low,
        k_update_interval,
        omega_rebuild_threshold,
        use_corotational_kt,
        kt_coro_update_freq,
        theta_rebuild_threshold,
        kg_use_deformed_coords,
        kg_deflection_rebuild_rel_high,
        kg_deflection_rebuild_rel_low,
        displacement_mode: disp_mode,
        dofs_per_node,
        fluid_density,
        flow_velocity,
        rotor_radius,
        omega_mesh_name,
        omega_write_data,
        omega_vertex_coord: omega_vertex_coord_arr,
        velocity_write_data,
    };

    // ── Initial state ─────────────────────────────────────────────────────────
    let initial_state = if let (Some(u_arr), Some(v_arr), Some(a_arr)) = (u0, v0, a0) {
        let u = u_arr.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?.to_vec();
        let v = v_arr.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?.to_vec();
        let a = a_arr.as_slice().map_err(|e| PyRuntimeError::new_err(e.to_string()))?.to_vec();
        FsiInitialState { u, v, a, t: t0 }
    } else {
        FsiInitialState {
            u: vec![0.0; n_free],
            v: vec![0.0; n_free],
            a: vec![0.0; n_free],
            t: t0,
        }
    };

    // ── Build and configure solver ────────────────────────────────────────────
    let rust_assembler = assembler.inner().clone();
    let (k_full_rows, k_full_cols, _) = rust_assembler.assemble_k();
    let k_coo_map = setup::build_kg_coo_map(&k_full_rows, &k_full_cols, fd, &sys.k_rows, &sys.k_cols);
    let k_red_nnz = sys.k_rows.len();
    let mut solver = InertialRotorFsiSolver::new(
        config,
        rust_assembler,
        stepper,
        omega_provider,
        iface_nodes,
        masses,
        fd.to_vec(),
        k_coo_map,
        k_red_nnz,
        sys.k_rows.to_vec(),
        sys.k_cols.to_vec(),
    )
    .map_err(|e| PyRuntimeError::new_err(e.to_string()))?
    .with_initial_state(&initial_state)
    .map_err(|e| PyRuntimeError::new_err(e.to_string()))?;

    // ── Attach callback if provided ───────────────────────────────────────────
    if let Some(py_cb) = step_callback {
        solver = solver.with_step_callback(Box::new(
            move |t, step, dt, u, v, a, force_mag, forces_iface,
                  omega, alpha, theta, tau_aero, perf| {
                Python::attach(|py| {
                    let u_arr = Array1::from(u.to_vec()).into_pyarray(py);
                    let v_arr = Array1::from(v.to_vec()).into_pyarray(py);
                    let a_arr = Array1::from(a.to_vec()).into_pyarray(py);
                    let fi_arr = Array1::from(forces_iface.to_vec()).into_pyarray(py);
                    let perf_tuple = (perf.ct, perf.cp, perf.cq, perf.tsr);
                    py_cb
                        .call1(
                            py,
                            (
                                t, step as u64, dt,
                                u_arr, v_arr, a_arr,
                                force_mag, fi_arr,
                                omega, alpha, theta,
                                (tau_aero, perf_tuple.0, perf_tuple.1, perf_tuple.2, perf_tuple.3),
                            ),
                        )
                        .map(|_| ())
                        .map_err(|e| {
                            aeroelast_solvers::petsc::fsi::linear_elastic::FsiError::CallbackError(
                                e.to_string(),
                            )
                        })
                })
            },
        ));
    }

    let _ = py;
    let result = solver
        .run()
        .map_err(|e| PyRuntimeError::new_err(e.to_string()))?;

    Ok((
        result.u_final,
        result.v_final,
        result.a_final,
        result.times,
    ))
}


/// preCICE-free entry to the production Newmark stepper (fsi-analytic-ladder cases 1 and 2).
///
/// Takes the same global K / M COO, free DOFs, Rayleigh coefficients and `dt` as
/// `run_rotor_fsi_solver`, reduces and lumps them through the SAME code
/// (`setup::reduce_system`, `setup::build_newmark_stepper`), then advances the stepper
/// `n_steps` times from `(u0, v0)` under a constant nodal load `f_const` (reduced DOF
/// space, length `len(free_dofs)`; zero when omitted).
///
/// **Parked (default, `assembler=None`)**: no rotor physics, bit-identical to the case 1 entry.
///
/// **Rotating (`assembler` given)**: the rotating-frame operator of `run_rotor_fsi_solver` is
/// installed on the stepper by building a `RotorFsiSolver` (no preCICE session is opened) and
/// calling `install_rotating_operator(omega)`, i.e. the loop's own `apply_ksp`
/// (`K_SP = −ω² M_lump (I − n nᵀ)` from `lump_full_mass_diag`, and the Coriolis matrix
/// `G_cor = 2 m Ω̃` from `all_node_masses`) and `update_kg_if_needed` (`K_G` from the centrifugal
/// static solve at X0).  The flags `include_kg`, `include_ksp`, `include_coriolis` are the
/// binding's own (`include_coriolis` has effect only together with `include_ksp`, as in the loop).
/// `all_node_masses` is the per-node mass the binding receives from
/// `rotor._per_node_translational_masses`; `rotation_axis` / `rotation_center` default to none
/// (required).  Only the OPERATOR is installed: the load `f_const` is whatever the caller passes
/// (the centrifugal / Euler / gravity loads of the loop are not applied here).
///
/// The initial acceleration is the consistent one
/// (`setup::consistent_initial_acceleration`), `a0 = M⁻¹ (f − K_t u0 − C v0 − G_cor v0)`.
///
/// Returns `(times, history, m_diag)`:
/// * `times`   — `n_steps + 1` instants, `t_0 = 0`;
/// * `history` — `(n_steps + 1, n_rec)` displacements of `record_dofs` (reduced indices;
///   all free DOFs when `None`); row 0 is `u0`;
/// * `m_diag`  — the stepper's own lumped mass per reduced DOF (`NewmarkStepper::m_diag`).
#[pyfunction]
#[cfg(feature = "fsi")]
#[pyo3(signature = (k_rows, k_cols, k_vals, m_rows, m_cols, m_vals, free_dofs, eta_k, eta_m, beta, gamma, dt, n_steps, u0=None, v0=None, f_const=None, record_dofs=None, assembler=None, omega=0.0, rotation_axis=None, rotation_center=None, all_node_masses=None, include_kg=true, include_ksp=true, include_coriolis=true, dofs_per_node=6))]
#[allow(clippy::too_many_arguments)]
pub(crate) fn run_newmark_reduced_response<'py>(
    py: Python<'py>,
    k_rows: PyReadonlyArray1<i32>,
    k_cols: PyReadonlyArray1<i32>,
    k_vals: PyReadonlyArray1<f64>,
    m_rows: PyReadonlyArray1<i32>,
    m_cols: PyReadonlyArray1<i32>,
    m_vals: PyReadonlyArray1<f64>,
    free_dofs: PyReadonlyArray1<i32>,
    eta_k: f64,
    eta_m: f64,
    beta: f64,
    gamma: f64,
    dt: f64,
    n_steps: usize,
    u0: Option<PyReadonlyArray1<f64>>,
    v0: Option<PyReadonlyArray1<f64>>,
    f_const: Option<PyReadonlyArray1<f64>>,
    record_dofs: Option<PyReadonlyArray1<usize>>,
    assembler: Option<&PyMeshAssembler>,
    omega: f64,
    rotation_axis: Option<Vec<f64>>,
    rotation_center: Option<Vec<f64>>,
    all_node_masses: Option<PyReadonlyArray1<f64>>,
    include_kg: bool,
    include_ksp: bool,
    include_coriolis: bool,
    dofs_per_node: usize,
) -> PyResult<(
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray2<f64>>,
    Bound<'py, PyArray1<f64>>,
)> {
    use aeroelast_solvers::petsc::fsi::linear_elastic::FsiConfig;
    use aeroelast_solvers::petsc::fsi::rotor_fsi::{RotorFsiConfig, RotorFsiSolver};
    use aeroelast_solvers::petsc::fsi::rotor_physics::OmegaProvider;
    use aeroelast_solvers::petsc::fsi::setup;
    use pyo3::exceptions::{PyRuntimeError, PyValueError};

    fn err<E: std::fmt::Display>(e: E) -> PyErr {
        PyRuntimeError::new_err(e.to_string())
    }
    let kr = k_rows.as_slice().map_err(err)?;
    let kc = k_cols.as_slice().map_err(err)?;
    let kv = k_vals.as_slice().map_err(err)?;
    let mr = m_rows.as_slice().map_err(err)?;
    let mc = m_cols.as_slice().map_err(err)?;
    let mv = m_vals.as_slice().map_err(err)?;
    let fd = free_dofs.as_slice().map_err(err)?;

    if !(dt > 0.0 && dt.is_finite()) {
        return Err(PyValueError::new_err(format!("dt must be positive and finite, got {dt}")));
    }

    // Same reduction + lumped mass + stepper construction as run_rotor_fsi_solver.
    let sys = setup::reduce_system(kr, kc, kv, mr, mc, mv, fd, eta_k, eta_m);
    let n = sys.n_free;
    let stepper = setup::build_newmark_stepper(&sys, beta, gamma, dt)
        .map_err(|e| PyRuntimeError::new_err(e.to_string()))?;

    // Rotating operator: owned by a RotorFsiSolver (never `run()`: no preCICE session).
    let mut rotor: Option<RotorFsiSolver> = None;
    let mut stepper = Some(stepper);
    if let Some(asm) = assembler {
        let geometry = |name: &str, v: &Option<Vec<f64>>| -> PyResult<[f64; 3]> {
            let v = v
                .as_ref()
                .ok_or_else(|| PyValueError::new_err(format!("{name} is required with assembler")))?;
            <[f64; 3]>::try_from(v.as_slice())
                .map_err(|_| PyValueError::new_err(format!("{name} must have length 3")))
        };
        let axis = geometry("rotation_axis", &rotation_axis)?;
        let center = geometry("rotation_center", &rotation_center)?;
        let masses = all_node_masses
            .as_ref()
            .ok_or_else(|| PyValueError::new_err("all_node_masses is required with assembler"))?
            .as_slice()
            .map_err(err)?
            .to_vec();
        let inner = asm.inner().clone();
        let n_full_dofs = inner.dofs_count;
        let node_coords = inner.topology.node_coords.clone();
        let m_lumped_full = setup::lump_full_mass_diag(mr, mv, n_full_dofs);
        let config = RotorFsiConfig {
            fsi: FsiConfig {
                participant_name: String::new(),
                config_file: String::new(),
                coupling_mesh: String::new(),
                write_data: String::new(),
                read_data: String::new(),
                ramp_time: 0.0,
                force_max: None,
            },
            rotation_axis: axis,
            rotation_center: center,
            gravity: [0.0; 3],
            include_centrifugal: false,
            include_coriolis,
            include_euler: false,
            include_kg,
            kg_update_interval: 0,
            use_corotational_kt: false,
            kt_coro_update_freq: 1,
            include_ksp,
            ksp_omega_threshold: 1.0e-4,
            omega_rebuild_rel_high: 0.005,
            omega_rebuild_rel_low: 0.003,
            kg_use_deformed_coords: false,
            kg_deflection_rebuild_rel_high: 0.01,
            kg_deflection_rebuild_rel_low: 0.005,
            dofs_per_node,
            fluid_density: 0.0,
            flow_velocity: 0.0,
            rotor_radius: 0.0,
            omega_mesh_name: None,
            omega_write_data: None,
            omega_vertex_coord: None,
            velocity_write_data: None,
        };
        let mut solver = RotorFsiSolver::new(
            stepper.take().expect("stepper built above"),
            config,
            Vec::new(),
            Vec::new(),
            3,
            OmegaProvider::Constant { omega },
            node_coords,
            masses,
            m_lumped_full,
            sys.k_rows.clone(),
            sys.k_cols.clone(),
            fd.to_vec(),
            n_full_dofs,
            Some(inner),
        );
        solver.install_rotating_operator(omega).map_err(err)?;
        rotor = Some(solver);
    }
    let stepper: &mut aeroelast_solvers::petsc::elasticity::dynamic_newmark::NewmarkStepper =
        match (&mut rotor, &mut stepper) {
            (Some(r), _) => r.stepper_mut(),
            (None, Some(s)) => s,
            (None, None) => unreachable!("stepper is either owned here or by the rotor solver"),
        };

    let vec_or_zero = |name: &str, a: &Option<PyReadonlyArray1<f64>>| -> PyResult<Vec<f64>> {
        match a {
            None => Ok(vec![0.0; n]),
            Some(a) => {
                let v = a.as_slice().map_err(err)?.to_vec();
                if v.len() != n {
                    return Err(PyValueError::new_err(format!(
                        "{name} has length {}, expected n_free = {n}",
                        v.len()
                    )));
                }
                Ok(v)
            }
        }
    };
    let u0 = vec_or_zero("u0", &u0)?;
    let v0 = vec_or_zero("v0", &v0)?;
    let f = vec_or_zero("f_const", &f_const)?;

    let rec: Vec<usize> = match &record_dofs {
        None => (0..n).collect(),
        Some(r) => r.as_slice().map_err(err)?.to_vec(),
    };
    if let Some(&bad) = rec.iter().find(|&&d| d >= n) {
        return Err(PyValueError::new_err(format!(
            "record_dofs contains {bad}, outside the reduced space 0..{n}"
        )));
    }

    // Consistent initial acceleration a0 = M^-1 (f - K_t u0 - C v0 - G_cor v0).
    let m_diag = stepper.m_diag().to_vec();
    let a0 = setup::consistent_initial_acceleration(stepper, eta_k, eta_m, &f, &u0, &v0)
        .map_err(PyValueError::new_err)?;
    stepper.set_initial_conditions_with_acceleration(&u0, &v0, &a0);

    let mut times = Vec::with_capacity(n_steps + 1);
    let mut hist = Vec::with_capacity((n_steps + 1) * rec.len());
    times.push(0.0);
    hist.extend(rec.iter().map(|&d| u0[d]));
    for _ in 0..n_steps {
        let res = stepper
            .step(&f, dt)
            .map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
        times.push(res.t);
        let u = stepper.current_u();
        hist.extend(rec.iter().map(|&d| u[d]));
    }

    let hist = Array2::from_shape_vec((n_steps + 1, rec.len()), hist)
        .map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    Ok((
        Array1::from(times).into_pyarray(py),
        hist.into_pyarray(py),
        Array1::from(m_diag).into_pyarray(py),
    ))
}
