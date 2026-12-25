# T116 step 1: diagnosis (no edit under src/; package = `git archive` of ab5d2acf, whose src/ equals 137b3dff; keypoints.py sha256 1c8b407f...)

**Is the gmsh blade mesher of the L5 coupled runs affected? NO.** Neither the defect nor any fix of it can change the T126 runs.

## The defect
`KeyPoints.generate` (`src/aeroelast/models/blade/numad/objects/keypoints.py:165-169`) takes `np.min` / `np.max` of `np.nonzero(definition.leband)` (and `teband`). When a band is zero at every station the index array is empty: `ValueError: zero-size array to reduction operation minimum which has no identity`. The output is not a wrong number: the read of the yaml stops (`yaml_to_blade` -> `Blade.update_blade` -> `keypoints.generate`), so nothing is built. T124 (gmsh_skin.py) does not cover it.

## Where it happens (`scan_before.json`, `scan_before.log`)
- Whole official blade: never. 48 of the band entries that reach the mesher are nonzero, for LE and for TE. The yaml's band is zero at eta <= 0.0816 and eta >= 0.8163, but the lines need it zero at ALL stations. The leading zeros are given the first width, the trailing ones a 0.75 per station taper (existing NuMAD rule).
- A constant-section yaml of one station of the official blade (the prisms of T100 / T112 / T113): every station with zero width: eta 0, 0.0204, 0.0408, 0.0612, 0.0816 and all from 0.8163 to 1 (55 stations scanned, 18 fail, all at line 165; LE and TE are zero together).
- At those stations the reinforcement THICKNESS in the yaml is zero too.
- With T113's floor (1e-6 mm) the read succeeds at eta 0.8163 - 0.95 (10 stations) and still fails at eta <= 0.0816 and >= 0.9592 (8 stations) with a different error: `IndexError` at `stackdb.py:126`, `bom["sw"][k_web]`. A separate defect, not this task.

## Who reads the result
`leband` / `teband` are read only by `keypoints.py` and `Blade._interpolate_band`. The keypoint arrays go to `bom.py`, `stackdb.py`, `materialdb.py` (the legacy NuMAD products). No mesher in src/ reads those products. `GmshBladeMesh._arrays` (`gmsh_blade.py:649`) calls `generate_mesh_gmsh(blade.windio2_topology, ...)`; the topology holds the yaml source and a deepcopy of the definition, used for outer-shape fields only (`windio2_topology.py:250`, `gmsh_skin.py:1626`, `:2052`). The read is a gate for the mesher (an exception stops it), not an input. Readers outside src/: `tools/l3_bredt_mesh.py`, `tools/l7l_delta.py`, `tools/l7l_compreport.py`, `tools/l7m_frame.py` and one test matched a text search for the legacy products; not inspected one by one.

## Built-mesh proof
`l5tw_t116.py build [--poison]`: official blade, arguments of `cases/l5_twoway_rated/t126_ring_n20/fluid.yaml` (web floor 1 mm, tip cap on). `--poison` sets both bands, the keypoints, the bill of materials and the stacks to None after the read, before the mesher runs. N20: 38485 nodes, 39667 elements, all 11 arrays (nodes, connectivity, ply stacks, offsets, normals, model coordinates ...) byte-identical with and without the legacy products. N30: running when this was written; result in RESULT.md.
