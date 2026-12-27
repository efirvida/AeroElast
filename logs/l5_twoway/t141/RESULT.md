# T141 RESULT: `test_twist_estimator_box_skin_t53.py` asserts what its docstring says

Written by the parent: the worker stopped on a usage limit after hashing the pre-set (`README.md`, md5 ba7e2ed9..., `PRESET.md5`,
2026-12-27T13:07:40), editing the test and submitting the job. Job 11801765 COMPLETED 0:0, 5:06, on `sequana_cpu` instead of
`sequana_cpu_dev` (six refusals of the submit limit, `submit.log`). The pre-set hash still matches.

The four earlier tests are unchanged; five are added (one parametrised twice: 10 outcomes). **10 passed.** Values in `measured.json`:

| check | bound | measured |
|---|---|---|
| node-distance guard | 1e-6 m | 1.42e-14 m |
| `box_skin` against the stored `skin_between_arc`, 42 strips (was 4) | 1e-11 deg (new) | 3.7e-13 deg, strip 47 |
| ring against the stored `skin_arc`, 53 strips | 1e-11 deg (new; the 1e-6 stays) | 3.3e-13 deg, strip 49 |
| fallback set | equal to the expected list (was printed) | [0 - 3, 37, 48 - 52]; differs from the T53 NaN set by strip 11 only |
| strips that read the box and differ from the ring | all, by more than 1e-9 deg | 43 of 43; smallest 0.0034 deg (strip 34) |
| box against ring at the four station strips | more than 0.06 deg | smallest 0.0951 deg |

Mutations (`mut/M*.txt`, table of expected outcomes in section 6 of the pre-set, on scratch copies): each of M1 - M9 fails the tests
the table names and no other; M0 (control) passes all. The tracked reference is unchanged (md5 d2b17867...).

NOT covered, stated in the docstring: one mesh (N20) and one field; the reference shares today's estimator code, so this is a
regression guard and not an independent check that `box_skin` is the right rotation; strip 11 has no stored read.
