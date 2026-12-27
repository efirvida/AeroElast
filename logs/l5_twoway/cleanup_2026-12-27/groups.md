## 2. Delete candidates

| group | GiB | files | paths | what is lost |
|---|---|---|---|---|
| A1 dry/smoke/login runs | 0.03 | 654 | 62 | aborted/dry/smoke/login attempts; no result read by a closure (t126/t118 smoke runs are cited in their logs as start-up proofs) |
| A2 per-job TMPDIRs | 1.05 | 3979 | 711 | job TMPDIRs: MPI segments, caches, intermediate npz; 48 of them hold data products (a2_with_data.txt) |
| A3 pytest basetemps and check-* | 0.14 | 5974 | 39 | pytest scratch |
| A4 ompi session dirs | 0.61 | 606 | 65 | nothing (MPI shared-memory files) |
| A5 .frd/.chkp | 1.13 | 92 | 92 | CalculiX fields and OpenFAST restart points; .inp/.dat/.out stay |
| A6 diag_* | 0.00 | 3 | 1 | one diagnostic script and its sbatch |
| A7 verify_* bulk (tmp/bt/pp/tree copies only) | 0.66 | 16566 | 30 | verifier basetemps, TMPDIRs and mutated tree copies; the verifiers' scripts stay |
| A8 cargo target dirs | 2.41 | 5703 | 3 | cargo build caches; rebuild from the commit |
| B1 OpenFAST run.out parsed into tracked json | 9.87 | 89 | 89 | the time series: means/std stay in the tracked json, deck inputs and logs stay; re-reading needs an OpenFAST re-run |
| total | 15.90 | 33666 | 1092 | |

