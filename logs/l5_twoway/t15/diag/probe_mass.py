"""Is the diagonal mass the Newmark stepper gets (fsi.rs m_diag) the row-sum lumped mass?  N8 blade, same solver build as diag_keff.py.
usage: python probe_mass.py <case/solid.yaml> <workdir>"""
import logging, sys
from pathlib import Path
import numpy as np, scipy.sparse as sp
logging.getLogger().setLevel(logging.WARNING)
from aeroelast.solvers.fsi.runner import FSIRunner
runner = FSIRunner(sys.argv[1], working_dir=sys.argv[2])
mesh = runner._setup_mesh(); runner.mesh = mesh
runner._material = runner._create_material(); runner.solver = runner._create_solver(runner._build_model_config()); runner._apply_boundary_conditions()
sol = runner.solver
omega = float(sol._resolve_restart_omega_state(None, 0.0)["assembly_omega"])
sol._damping_enabled = False
(K_p, M_p), bc, KG_p = sol._assemble_system_matrices(omega)
ai, aj, av = M_p.getValuesCSR()
rows = np.repeat(np.arange(len(ai) - 1), np.diff(ai)).astype(np.int32)
free = np.asarray(bc.free_dofs, np.int32)
dof_map = -np.ones(M_p.getSize()[0], np.int64); dof_map[free] = np.arange(len(free))
ok = (dof_map[rows] >= 0) & (dof_map[aj] >= 0)
mv_red = av[ok]; n_free = len(free)
print("M nnz", len(av), "n_full", M_p.getSize()[0], "reduced entries", len(mv_red), "n_free", n_free, "offdiag entries", int((rows != aj).sum()))
m_diag_rust = np.zeros(n_free); m_diag_rust[:min(n_free, len(mv_red))] = np.abs(mv_red[:n_free])   # fsi.rs: (0..).zip(mv_red.iter()), m_diag[row] += |v| for row < n_free
Mr = sp.csr_matrix((av, aj, ai), shape=M_p.getSize())[free][:, free]
m_rowsum = np.asarray(abs(Mr).sum(1)).ravel()
d = Mr.diagonal()
print("true row-sum |M| (free): min %.3e median %.3e max %.3e ; M diag: min %.3e median %.3e max %.3e" % (m_rowsum.min(), np.median(m_rowsum), m_rowsum.max(), d.min(), np.median(d), d.max()))
print("rust-style m_diag (first n_free reduced COO entries): min %.3e median %.3e max %.3e ; ratio to row-sum: median %.3e, min %.3e, max %.3e" % (m_diag_rust.min(), np.median(m_diag_rust), m_diag_rust.max(), np.median(m_diag_rust / m_rowsum), (m_diag_rust / m_rowsum).min(), (m_diag_rust / m_rowsum).max()))
print("total mass: sum row-sum translational %.1f kg ; sum rust-style m_diag over translational free dofs %.1f kg" % (m_rowsum[(free % 6) == 0].sum(), m_diag_rust[(free % 6) == 0].sum()))
print("rotational dofs: row-sum median %.3e; rust-style median %.3e" % (np.median(m_rowsum[(free % 6) >= 3]), np.median(m_diag_rust[(free % 6) >= 3])))
