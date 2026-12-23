# T118 Step B pre-set, addendum 1: PROPOSED, NOT IN FORCE (written 2026-12-23 at about 17:25 -03:00, after the smoke; needs the parent's / user's decision before anything is submitted)

`STEP_B_PRESET.md` (sha256 `39b8a3bd12a8c494d5c2afa2cd2cf638de33825929f73bf99f2e52a1f05b3862`, frozen 2026-12-23T17:01:24-03:00) is NOT edited and its section 9 says that a failed smoke gate blocks the coupled submissions. The smoke ran (jobs 11797636 = A tilted, 11797657 = B control, `sequana_cpu_dev`, both COMPLETED 0:0, 0.4 s) and **one gate fails as written: S4**. Nothing was submitted. This file states the failure, the evidence that the gate was over-strict, and a replacement that is NOT adopted by the worker: adopting a changed gate after seeing its value is exactly what the pre-set forbids, so the decision is not the worker's.

## 1. What failed

S4 (pre-set section 9): "CCBlade converges: `bem_root_failures.csv` header only, over the 40 windows."
Measured (`smoke_gates.json`, `smoke_series.out`): A has 211 root-failure rows (22 with `Converged = 1`, 34 windows, strips 45-52 of 53), B has 226 (21 converged, 34 windows, strips 46-52); fluid logs carry the matching `NaNs at <strip>/53` lines. All rows are in the first 0.4 s, which is the impulsive start (zero deflection, `omega_ramp_time 0`, `force_ramp_time 0`).

## 2. Why the gate was over-strict (stored runs, all with the same recorder)

| stored run (rated point, production-family case) | root-failure rows | within the first 0.4 s | `Converged = 1` rows | rows after 22 s | health read of that run |
|---|---:|---:|---:|---:|---|
| N20 11796547 (T107) | 428 | 358 | 40 | 2 (non-converged) | `recorded, none` (read window converged = 0), HEALTHY |
| N30 11791945 (T69) | 384 | 311 | 39 | 1 | (run before T107's reading rule; file recorded) |
| N20 11790528 (T64) | no file (predates the T66 recorder) | | | | |

The standing criterion (T66 / T107 / `tools/l5tw_t61_health.root_failure_check`, and the pre-set's own G-R of section 8) is: a CONVERGED failure inside the READ window fails; start-up failures are recorded. Both stored runs that carry the recorder would fail the literal S4. The pre-set's S4 was written without checking that the start-up of the stored coupled runs fails the same way; that is an error of the pre-set, found by the smoke, not a defect of the configuration.

## 3. The proposed replacement (S4'), for the parent to adopt, change or reject

**S4'**: `bem_root_failures.csv` exists for both smoke runs (the recorder is active: absence would be "not observable", never zero); its rows are REPORTED as information (count, windows, strips, `Converged` flags), and the criterion that governs reading is unchanged: G-R (a converged root-search failure inside the read window (22.79, 60] s fails the health verdict; `not observable` = unknown). Under S4' the smoke passes S4. If adopted: hash this addendum (`sha256sum` + time into `addendum1_sha256.txt`) BEFORE the submissions, and the coupled runs proceed with the commands of `STEP_B_STATUS.md` section 5.

## 4. The other smoke gates (for completeness; they do not depend on S4')

S1 PASS (both exit 0 / 0, proofs OK, case diffs OK). S2 PASS (`Gravity Torque` ratio A / B median 0.994517 over 37 windows; cos 6 deg = 0.994522). S3 PASS (6.45 rpm exact, TSR to 5.6e-8). S5 PASS by the letter, with a **missed prediction**: the A - B tip flap at 0.4 s is **+0.0282 m**, positive (sign confirmed, outside the predicted +0.05 .. +0.45 m, above the 0.02 m blocking limit); the series is +0.0015, +0.0040, +0.0051, +0.0282 m at 0.1, 0.2, 0.3, 0.4 s, always positive and always below the free-fall bound 0.5 g sin(6 deg) t^2 = 0.0051, 0.0205, 0.046, 0.082 m, but not smooth (the A and B runs differ in their start-up root-failure histories); the prediction's static-equivalent / dynamic-factor basis was inconsistent (the response of a mode of frequency w to a body acceleration a is (a / w^2)(1 - cos wt), bounded by the free-fall value). S6 PASS.
