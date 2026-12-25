# T116 independent verification (2026-12-25; read-only, uncommitted change on HEAD ab5d2acf)

Scripts (own): `mesh_probe.py`, `stations.py`, `ghost.py`, `geom.py`, `cmp.py`, `run.sh`; outputs in `out/`.
Import recipe: PYTHONPATH symlink; `aeroelast.__file__` printed; keypoints.py 1c8b407f (HEAD export `head/`) / 89ef796d (working tree).
All run on the login node; no SLURM job submitted or touched; nothing in the repository edited.

**No blocking finding. The T126 coupled runs stand with respect to T116: YES.**

## C1 CONFIRMED
Independent of the mesh argument, the runs cannot see the edit:
- All four run logs print `T126 PROOF imports` from `$SCRATCH/tmp/l5_t126/snap/src`; that src/aeroelast is identical to `git archive HEAD` (diff -rq); its keypoints.py is 1c8b407f; its SHA256 list still verifies.
- The runs had meshed by 11:38 (preCICE directories 10:32 and 11:37-11:38); the src edit is 11:51:57.
(a) Call graph:
- `gmsh_blade.py:651-663`: Blade().read_yaml, then only `blade.windio2_topology` goes to `generate_mesh_gmsh`.
- `yaml_to_blade` runs the legacy products first (`blade.py:103-107`), then builds WindIO2Topology(source, sha, definition) at `yaml_to_blade.py:192`; the topology keeps a deepcopy of the definition (`windio2_topology.py:126`).
- keypoints.py does modify `definition.leband/teband` in place (lines 200, 204), so the copy carries its output, but no reader exists: leband/teband are read only in keypoints.py and `blade.py:179-180`. The mesher uses the definition for span / twist / outer shape only (`gmsh_skin.py:101, 1626, 2052-2060`, `windio2_topology.py:250-255`).
- Key arcs / points, bom, stackdb, materialdb are read by no mesher or solver module in src/.
- Properties: solid `runner.py:863` generate, `runner.py:1138-1158` -> `build_rust_properties(numad_mesh_data)`; fluid `run_bem_fsi.py:164-170, 279-284`. `numad_mesh_data` comes from the mesher's own tables (`gmsh_blade.py:136-145, 577-581`), not from the legacy stacks.
(b) Measurement: T126 solid.yaml (scratch copy) through `FSIRunner._setup_mesh` (generate, cone, rcm renumber), `_extract_blade_properties`, `_build_model_config`, `MeshAssembler`. SHA-256 of every array.
- Determinism, N20 HEAD twice: no array differs. N20 HEAD vs working tree: none of 33071 arrays differs (38485 nodes / 39667 elements). N30 HEAD vs working tree: see `out/cmp.out` (83953 / 85721), none differs.
- Compared: node ids and coordinates; connectivity, element ids and types; every element set (33029 SEC sets at N20, skin, webs, tip cap) and node set; the mesher's raw arrays (nodes, elements, surfaces, params, layup id, normals, offsets, areas, material / layup tables); per element ply stack, total thickness, areal density, 6x6 ABD, transverse shear matrix, ply count, shear correction factor; ply data of every property; materials; assembled K and M (CSR indices and values).
- Not compared: K_G / K_SP and a time step (functions of the same inputs and the same .so). The fluid participant's mesh was not built separately: same generator, same parameters, same raw arrays.

## C2 CONFIRMED
HEAD, constant sections at eta 0, 0.0612, 0.0816, 0.85, 0.90, 0.95, 0.9592, 1.0: ValueError from keypoints.py:165. Eta 0.10-0.81 (10 stations) and the official whole blade read (48 of 53 band entries nonzero, LE and TE). An empty index array can only raise, so no wrong number is possible on HEAD.

## C3 CONFIRMED for the official blade and its sections; the general wording is too strong
- Official blade and 10 stations that read on HEAD: every attribute of keypoints, stackdb, bom, materialdb, geometry, definition and topology definition identical by value.
- New reads (0.85, 0.90, 0.95): band 0 / 0, no reinforcement ply.
- "Output is zero width" holds for the definition's band. The legacy REGIONS get the minimum widths (LE 1 %, TE 2 % / 4 % of the side arc).
- Zero width with NONZERO thickness (eta 0.90, 2 mm set by hand): HEAD stops; the fix reads and the legacy stacks hold 0.00281 (TE PS) / 0.00283 (LE) / 0.00570 m3 (TE SS) of reinforcement the yaml gives no width. Disclosed by the worker (README "Limit of Z", rule N). No official section is such an input and no mesher reads the stacks.
- Own false alarm: `geometry.surface_fraction` differed bytewise, also HEAD against HEAD; it is float128 and the padding bytes are uninitialised. Equal by value.

## C4 CONFIRMED, with a limit on the time evidence
- Own run of the test file: HEAD export 9 failed (all this ValueError), 1 passed; working tree 10 passed.
- Mutants: width invented for a zero band: 7 fail; LE extent taken from TE: 2 fail; extent (0, 0) instead of (0, n-1): 10 pass, an equivalent mutant (tapering zeros gives zeros).
- `git status` / `git diff --stat`: only keypoints.py under src/, the new test and tool, and the T126 .out files the running jobs write. No tolerance, band, anchor or registry file. The one g4 failure is in known-red-full.txt:22.
- README sha256 d573c595 matches. File times: pre-set 11:51:19, red 11:51:46, src 11:51:57, green 11:52:31, "after" builds from 11:53:51. These are mtimes and a self-written time file, not a commit. Pre-set, DIAGNOSIS and the test file share one second. The before and poison builds and the floor results preceded the pre-set, which the README discloses for DIAGNOSIS.md.

## C5 CONFIRMED: pre-existing; the fix exposes it at 8 stations, does not create it
- HEAD, eta 0.35 section (bands nonzero) with the web laminates set to zero: IndexError at stackdb.py:126, no zero band involved. Cause: a web with no laminate anywhere gives no bom["sw"] entry while the loop runs over n_webs.
- At eta <= 0.0816 and >= 0.9592 both web laminates are zero, so once the ValueError is gone the read stops there instead. Still an exception, not a wrong number.
- The whole blade reads. The gmsh mesher is reached only after a read, so such a yaml stops before meshing; the official blade does not.

## Not verified
The g3 / g4 suite runs were read from their outputs, not repeated.
