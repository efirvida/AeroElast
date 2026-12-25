# REHEARSAL on runs 11790528 / 11791945 (pre-fix mesh, NOT T126 results)

Rule: `README.md` (pre-set, rev 1). Two meshes are not a convergence proof. No class, band, default or estimator changes; nothing is said about 0.95 R; T116 is open.

## Runs

| case | run | readable | failed gates | fallback strips |
|---|---|---|---|---|
| ring_n20 | /scratch/leahk/eduardo.donestevez/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528 | NO | SLURM log: both participants exit 0, COMPLETE; in-job proof T126 PROOF OK; root-search failures recorded and observable | [] |
| ring_n30 | /scratch/leahk/eduardo.donestevez/l5_twoway/t69/n30_sv_tight60_t69_kgu_false-11791945 | NO | SLURM log: both participants exit 0, COMPLETE; in-job proof T126 PROOF OK | [] |
| cut_n20 | - | NO | no run read | - |
| cut_n30 | - | NO | no run read | - |

## Mesh rule, fed read (deg)

| estimator / row | N20 | N30 | gap to 0R N20 | N30 | d_mesh | label | predicted label | above twice the static figure |
|---|---|---|---|---|---|---|---|---|
| ring/W1 | - | - | - | - | - | NOT READ | - | - |
| ring/W2 | - | - | - | - | - | NOT READ | - | - |
| ring/W3 | - | - | - | - | - | NOT REPORTABLE (L274): listed, not judged | - | - |
| flat_cut/W1 | - | - | - | - | - | NOT READ | - | - |
| flat_cut/W2 | - | - | - | - | - | NOT READ | - | - |
| flat_cut/W3 | - | - | - | - | - | NOT REPORTABLE (L274): listed, not judged | - | - |

## Nearer or farther (mesh-supported rows only)

None.

## Change of the read and of the load (F = mean field of the ring run, deg)

| mesh / row | ring fed | ring(F) | flat cut(F) | read: flat cut(F) - ring(F) | load: cut run fed - flat cut(F) | sampling offset |
|---|---|---|---|---|---|---|
| N20 | not read: ring run not readable | | | | | |
| N30 | not read: ring run not readable | | | | | |

## Other rows against 0R, information only, not judged again

No long read found.
