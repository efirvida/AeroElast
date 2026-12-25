# L5 T126 RESULT: ring and flat cut, N20 and N30

Rule: `README.md` (pre-set, rev 1). Two meshes are not a convergence proof. No class, band, default or estimator changes; nothing is said about 0.95 R; T116 is open.

## Runs

| case | run | readable | failed gates | fallback strips |
|---|---|---|---|---|
| ring_n20 | /scratch/leahk/eduardo.donestevez/l5_twoway/t126/ring_n20-11800098 | yes | none | [] |
| ring_n30 | /scratch/leahk/eduardo.donestevez/l5_twoway/t126/ring_n30-11800096 | yes | none | [] |
| cut_n20 | /scratch/leahk/eduardo.donestevez/l5_twoway/t126/cut_n20-11800099 | yes | none | [0] |
| cut_n30 | /scratch/leahk/eduardo.donestevez/l5_twoway/t126/cut_n30-11800097 | yes | none | [0] |

## Mesh rule, fed read (deg)

| estimator / row | N20 | N30 | gap to 0R N20 | N30 | d_mesh | label | predicted label | above twice the static figure |
|---|---|---|---|---|---|---|---|---|
| ring/W1 | -0.3843 | -0.3857 | +0.5867 | +0.5853 | 0.0014 | mesh-supported at two meshes | hit | no (limit 0.04) |
| ring/W2 | -2.0064 | -1.8903 | +0.5462 | +0.6622 | 0.1161 | NOT mesh-supported, no statement | hit | no (limit 0.26) |
| ring/W3 | -4.2124 | -4.2006 | -0.3624 | -0.3507 | - | NOT REPORTABLE (L274): listed, not judged | - | - |
| flat_cut/W1 | -0.3870 | -0.3860 | +0.5840 | +0.5850 | 0.0010 | mesh-supported at two meshes | hit | no (limit 0.04) |
| flat_cut/W2 | -1.9603 | -1.9405 | +0.5923 | +0.6120 | 0.0198 | mesh-supported at two meshes | hit | no (limit 0.08) |
| flat_cut/W3 | -4.2285 | -4.2142 | -0.3786 | -0.3643 | - | NOT REPORTABLE (L274): listed, not judged | - | - |

## Nearer or farther (mesh-supported rows only)

- ring/W1, N20: farther than the closing table (pre-fix mesher, ring) (absolute gap +0.0103 deg)
- ring/W1, N30: farther than the closing table (pre-fix mesher, ring) (absolute gap +0.0104 deg)
- flat_cut/W1, N20: farther than the closing table (pre-fix mesher, ring) (absolute gap +0.0076 deg)
- flat_cut/W1, N20: nearer than the ring run, same mesh (absolute gap -0.0027 deg)
- flat_cut/W1, N30: farther than the closing table (pre-fix mesher, ring) (absolute gap +0.0101 deg)
- flat_cut/W1, N30: nearer than the ring run, same mesh (absolute gap -0.0003 deg)
- flat_cut/W2, N20: farther than the closing table (pre-fix mesher, ring) (absolute gap +0.2260 deg); that baseline is itself NOT mesh-supported
- flat_cut/W2, N20: farther than the ring run, same mesh (absolute gap +0.0461 deg); that baseline is itself NOT mesh-supported
- flat_cut/W2, N30: farther than the closing table (pre-fix mesher, ring) (absolute gap +0.1287 deg); that baseline is itself NOT mesh-supported
- flat_cut/W2, N30: nearer than the ring run, same mesh (absolute gap -0.0502 deg); that baseline is itself NOT mesh-supported

## Change of the read and of the load (F = mean field of the ring run, deg)

| mesh / row | ring fed | ring(F) | flat cut(F) | read: flat cut(F) - ring(F) | load: cut run fed - flat cut(F) | sampling offset |
|---|---|---|---|---|---|---|
| N20 W1 | -0.3843 | -0.3839 | -0.3836 | +0.0004 | -0.0035 | -0.0004 |
| N20 W2 | -2.0064 | -2.0056 | -1.9530 | +0.0526 | -0.0073 | -0.0008 |
| N20 W3 (not reportable) | -4.2124 | -4.2113 | -4.2240 | -0.0128 | -0.0045 | -0.0011 |
| N30 W1 | -0.3857 | -0.3853 | -0.3848 | +0.0005 | -0.0013 | -0.0004 |
| N30 W2 | -1.8903 | -1.8895 | -1.9385 | -0.0490 | -0.0020 | -0.0008 |
| N30 W3 (not reportable) | -4.2006 | -4.1995 | -4.2129 | -0.0134 | -0.0013 | -0.0011 |

Post-process flat cut, abs(N30 - N20), information, no label: W1 0.0012, W2 0.0145

## Other rows against 0R, information only, not judged again

No long read found.
