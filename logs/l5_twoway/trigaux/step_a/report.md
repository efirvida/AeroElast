# T114 Step A report (machine-written by `tools/l5tw_t114_trigaux_stepa.py report`; numbers are window means, verdicts are the pre-set rule)

## Rows: nominal against the paper BEM column [P, unverified]

| row | ours | paper | gap | band | floor | bracket range (incl. nominal) | rule | final | withheld by |
|---|---:|---:|---:|---:|---:|---:|---|---|---|
| flap | 11.8742 | 11.7600 | +0.1142 | 0.5880 | 1.8783 | 1.8783 | REPRODUCED | REPRODUCED | - |
| edge | -1.0123 | -1.0200 | +0.0077 | 0.0510 | 0.3107 | 0.3107 | REPRODUCED | REPRODUCED | - |
| torsion | -2.8316 | -2.8300 | -0.0016 | 0.1415 | 0.4093 | 0.4093 | REPRODUCED | REPRODUCED | - |
| ct_rigid | 0.8055 | 0.8040 | +0.0015 | 0.0402 | 0.0973 | 0.0973 | REPRODUCED | REPRODUCED | - |
| cp_rigid | 0.4874 | 0.4880 | -0.0006 | 0.0244 | 0.0080 | 0.0080 | REPRODUCED | REPRODUCED | - |
| d_ct | -8.3123 | -8.9552 | +0.6429 | 0.2000 | 1.8984 | 1.8984 | NOT REPRODUCED | NOT REPRODUCED | - |
| d_cp | -0.9513 | -1.8443 | +0.8930 | 0.2000 | 5.1925 | 5.1925 | NOT REPRODUCED | NOT REPRODUCED | - |

## Gates

* nom_flex: {"G1_complete": true}
* nom_rigid: {"G1_complete": true}
* pitchm1_flex: {"G1_complete": true}
* pitchm1_rigid: {"G1_complete": true}
* pitchp1_flex: {"G1_complete": true}
* pitchp1_rigid: {"G1_complete": true}
* rho1200_flex: {"G1_complete": true}
* rho1200_rigid: {"G1_complete": true}
* ua0_flex: {"G1_complete": true}
* ua0_rigid: {"G1_complete": true}
* skew0_flex: {"G1_complete": true}
* skew0_rigid: {"G1_complete": true}
* hub3_flex: {"G1_complete": true}
* hub3_rigid: {"G1_complete": true}
* dt020_flex: {"G1_complete": true}
* dt020_rigid: {"G1_complete": true}
* towerflex_flex: {"G1_complete": true}
* towerflex_rigid: {"G1_complete": true}
* toweraero_flex: {"G1_complete": true}
* toweraero_rigid: {"G1_complete": true}
* tors10_flex: {"G1_complete": true}
* mu10_flex: {"G1_complete": true}
* bdord12_flex: {"G1_complete": true}
* bdref4_flex: {"G1_complete": true}
* table0r_flex: {"G1_complete": true}
* G2_settled_nominal: {"flap": {"ok": true, "drift": 2.7505155664186987e-06, "tolerance": 0.1176}, "edge": {"ok": true, "drift": 7.144858604313242e-06, "tolerance": 0.0102}, "torsion": {"ok": true, "drift": 8.2806595278484e-06, "tolerance": 0.028300000000000006}, "ct_rigid": {"ok": true, "drift": 8.323429723233744e-09, "tolerance": 0.008040000000000002}, "cp_rigid": {"ok": true, "drift": 2.160768175496486e-09, "tolerance": 0.004880000000000001}, "ct_flex": {"ok": true, "drift": 2.8056011736055098e-08, "tolerance": 0.00732}, "cp_flex": {"ok": true, "drift": 1.3630159939603814e-07, "tolerance": 0.00479}, "d_ct": {"ok": true, "drift": 9.779919984964636e-06, "tolerance": 0.04000000000000001}, "d_cp": {"ok": true, "drift": 3.7049795109656e-05, "tolerance": 0.04000000000000001}}
* G3_rigid_residual: {"ok": true, "flap_m": 0.014901112834826003, "limit_m": 0.1}
* G4_frame_proven: true
* G2_settled_pitchm1: {"flap": {"ok": true, "drift": 2.0442618442473304e-06, "tolerance": 0.1176}, "edge": {"ok": true, "drift": 7.490582591973549e-07, "tolerance": 0.0102}, "torsion": {"ok": true, "drift": 2.649569650348127e-06, "tolerance": 0.028300000000000006}, "d_ct": {"ok": true, "drift": 0.0001520570655380027, "tolerance": 0.04000000000000001}, "d_cp": {"ok": true, "drift": 4.997961626784786e-05, "tolerance": 0.04000000000000001}, "ct_rigid": {"ok": true, "drift": 3.436574769200007e-08, "tolerance": 0.008040000000000002}, "cp_rigid": {"ok": true, "drift": 1.3252417607745315e-08, "tolerance": 0.004880000000000001}}
* G2_settled_pitchp1: {"flap": {"ok": true, "drift": 5.671586272626428e-06, "tolerance": 0.1176}, "edge": {"ok": true, "drift": 2.7740170584822366e-05, "tolerance": 0.0102}, "torsion": {"ok": true, "drift": 1.8103214956877167e-05, "tolerance": 0.028300000000000006}, "d_ct": {"ok": true, "drift": 3.2938164306273165e-05, "tolerance": 0.04000000000000001}, "d_cp": {"ok": true, "drift": 0.0001101006141923655, "tolerance": 0.04000000000000001}, "ct_rigid": {"ok": true, "drift": 3.849923713161729e-10, "tolerance": 0.008040000000000002}, "cp_rigid": {"ok": true, "drift": 3.587283525785523e-09, "tolerance": 0.004880000000000001}}
* G2_settled_rho1200: {"flap": {"ok": true, "drift": 2.678842362158207e-06, "tolerance": 0.1176}, "edge": {"ok": true, "drift": 9.229748335282117e-06, "tolerance": 0.0102}, "torsion": {"ok": true, "drift": 8.177458743041655e-06, "tolerance": 0.028300000000000006}, "d_ct": {"ok": true, "drift": 8.8229883168367e-06, "tolerance": 0.04000000000000001}, "d_cp": {"ok": true, "drift": 3.2638679647867264e-05, "tolerance": 0.04000000000000001}, "ct_rigid": {"ok": true, "drift": 8.291468733823137e-09, "tolerance": 0.008040000000000002}, "cp_rigid": {"ok": true, "drift": 2.245031882619486e-09, "tolerance": 0.004880000000000001}}
* G2_settled_ua0: {"flap": {"ok": true, "drift": 4.692958851748585e-06, "tolerance": 0.1176}, "edge": {"ok": true, "drift": 2.964582354714196e-06, "tolerance": 0.0102}, "torsion": {"ok": true, "drift": 4.0294416548292133e-05, "tolerance": 0.028300000000000006}, "d_ct": {"ok": true, "drift": 0.00011534091198761587, "tolerance": 0.04000000000000001}, "d_cp": {"ok": true, "drift": 7.468104846752865e-05, "tolerance": 0.04000000000000001}, "ct_rigid": {"ok": true, "drift": 5.509868117314909e-10, "tolerance": 0.008040000000000002}, "cp_rigid": {"ok": true, "drift": 5.617667442336938e-11, "tolerance": 0.004880000000000001}}
* G2_settled_skew0: {"flap": {"ok": true, "drift": 2.558042476508149e-06, "tolerance": 0.1176}, "edge": {"ok": true, "drift": 7.253313940580597e-06, "tolerance": 0.0102}, "torsion": {"ok": true, "drift": 8.12286598295131e-06, "tolerance": 0.028300000000000006}, "d_ct": {"ok": true, "drift": 8.848024146246303e-06, "tolerance": 0.04000000000000001}, "d_cp": {"ok": true, "drift": 3.675223898547131e-05, "tolerance": 0.04000000000000001}, "ct_rigid": {"ok": true, "drift": 1.592303033870479e-08, "tolerance": 0.008040000000000002}, "cp_rigid": {"ok": true, "drift": 3.126136738362817e-09, "tolerance": 0.004880000000000001}}
* G2_settled_hub3: {"flap": {"ok": true, "drift": 2.4244604137635406e-06, "tolerance": 0.1176}, "edge": {"ok": true, "drift": 7.461463717106653e-06, "tolerance": 0.0102}, "torsion": {"ok": true, "drift": 7.477685555201674e-06, "tolerance": 0.028300000000000006}, "d_ct": {"ok": true, "drift": 5.850867212942035e-06, "tolerance": 0.04000000000000001}, "d_cp": {"ok": true, "drift": 3.12974519856013e-05, "tolerance": 0.04000000000000001}, "ct_rigid": {"ok": true, "drift": 8.137779228256647e-09, "tolerance": 0.008040000000000002}, "cp_rigid": {"ok": true, "drift": 1.2901403279030887e-09, "tolerance": 0.004880000000000001}}
* G2_settled_dt020: {"flap": {"ok": true, "drift": 1.6203989954277631e-06, "tolerance": 0.1176}, "edge": {"ok": true, "drift": 4.397164364178252e-06, "tolerance": 0.0102}, "torsion": {"ok": true, "drift": 4.742005626834356e-06, "tolerance": 0.028300000000000006}, "d_ct": {"ok": true, "drift": 3.347397356989745e-05, "tolerance": 0.04000000000000001}, "d_cp": {"ok": true, "drift": 6.601446069787187e-05, "tolerance": 0.04000000000000001}, "ct_rigid": {"ok": true, "drift": 4.968957978412902e-08, "tolerance": 0.008040000000000002}, "cp_rigid": {"ok": true, "drift": 3.712172302883232e-08, "tolerance": 0.004880000000000001}}
* G2_settled_towerflex: {"flap": {"ok": true, "drift": 0.00011380047632414403, "tolerance": 0.1176}, "edge": {"ok": true, "drift": 0.0002562459046591137, "tolerance": 0.0102}, "torsion": {"ok": true, "drift": 5.090747069180779e-05, "tolerance": 0.028300000000000006}, "d_ct": {"ok": true, "drift": 0.00035264037489035616, "tolerance": 0.04000000000000001}, "d_cp": {"ok": true, "drift": 0.0006235321370229308, "tolerance": 0.04000000000000001}, "ct_rigid": {"ok": true, "drift": 2.688883553703114e-06, "tolerance": 0.008040000000000002}, "cp_rigid": {"ok": true, "drift": 7.805338973154718e-06, "tolerance": 0.004880000000000001}}
* G2_settled_toweraero: {"flap": {"ok": true, "drift": 3.0742560674923425e-06, "tolerance": 0.1176}, "edge": {"ok": true, "drift": 7.448002564025558e-06, "tolerance": 0.0102}, "torsion": {"ok": true, "drift": 8.42064987871538e-06, "tolerance": 0.028300000000000006}, "d_ct": {"ok": true, "drift": 6.979343492474754e-06, "tolerance": 0.04000000000000001}, "d_cp": {"ok": true, "drift": 2.953546339723445e-05, "tolerance": 0.04000000000000001}, "ct_rigid": {"ok": true, "drift": 1.158822193758624e-08, "tolerance": 0.008040000000000002}, "cp_rigid": {"ok": true, "drift": 1.0731225297266889e-08, "tolerance": 0.004880000000000001}}
* G2_settled_tors10: {"flap": {"ok": true, "drift": 2.4210022679937993e-06, "tolerance": 0.1176}, "edge": {"ok": true, "drift": 5.111532941803887e-06, "tolerance": 0.0102}, "torsion": {"ok": true, "drift": 6.950246918879799e-06, "tolerance": 0.028300000000000006}, "d_ct": {"ok": true, "drift": 7.956391300467658e-06, "tolerance": 0.04000000000000001}, "d_cp": {"ok": true, "drift": 3.4007708826777616e-05, "tolerance": 0.04000000000000001}}
* G2_settled_mu10: {"flap": {"ok": true, "drift": 3.5364244865832006e-08, "tolerance": 0.1176}, "edge": {"ok": true, "drift": 1.5794323626749929e-09, "tolerance": 0.0102}, "torsion": {"ok": true, "drift": 1.3090944328553178e-08, "tolerance": 0.028300000000000006}, "d_ct": {"ok": true, "drift": 3.995067956452658e-07, "tolerance": 0.04000000000000001}, "d_cp": {"ok": true, "drift": 1.3672846743695288e-06, "tolerance": 0.04000000000000001}}
* G2_settled_bdord12: {"flap": {"ok": true, "drift": 2.6880721275546193e-06, "tolerance": 0.1176}, "edge": {"ok": true, "drift": 6.3307143032265145e-06, "tolerance": 0.0102}, "torsion": {"ok": true, "drift": 8.533578744529535e-06, "tolerance": 0.028300000000000006}, "d_ct": {"ok": true, "drift": 1.106992574229082e-05, "tolerance": 0.04000000000000001}, "d_cp": {"ok": true, "drift": 4.025107481764323e-05, "tolerance": 0.04000000000000001}}
* G2_settled_bdref4: {"flap": {"ok": true, "drift": 2.756806475545659e-06, "tolerance": 0.1176}, "edge": {"ok": true, "drift": 8.192042571186775e-06, "tolerance": 0.0102}, "torsion": {"ok": true, "drift": 8.563553198559504e-06, "tolerance": 0.028300000000000006}, "d_ct": {"ok": true, "drift": 9.88718344885342e-06, "tolerance": 0.04000000000000001}, "d_cp": {"ok": true, "drift": 3.631313632013189e-05, "tolerance": 0.04000000000000001}}
* G2_settled_table0r: {"flap": {"ok": true, "drift": 2.8755009964243072e-06, "tolerance": 0.1176}, "edge": {"ok": true, "drift": 1.4384767408115451e-05, "tolerance": 0.0102}, "torsion": {"ok": true, "drift": 1.0253619592059948e-05, "tolerance": 0.028300000000000006}, "d_ct": {"ok": true, "drift": 1.431938700946489e-05, "tolerance": 0.04000000000000001}, "d_cp": {"ok": true, "drift": 6.607117845058852e-05, "tolerance": 0.04000000000000001}}

## Frame proof

* chk_edge90: {"check": "chk_edge90", "measured": [0.13532429965625, -1.21494305], "estimate_dominant": -1.0439159284555537, "ok": true, "why": ""}
* chk_edge270: {"check": "chk_edge270", "measured": [-0.14379866400000002, 1.2148491099999998], "estimate_dominant": 1.0439159284555537, "ok": true, "why": ""}
* chk_tilt: {"check": "chk_tilt", "measured": [0.162766099, 0.0018099894499999998], "estimate_dominant": 0.15561643272187894, "ok": true, "why": ""}
* chk_cone: {"check": "chk_cone", "measured": [-0.23426099100000003, 0.020167224100000002], "estimate_dominant": -0.2224778657561029, "ok": true, "why": ""}
* flap_thrust: {"ok": true, "flap": 11.874168663316054, "thrust_N": 1650364.3168784084}
* twist: {"ok": true, "bd_tip_rdz_deg": -2.831560777102773, "minus_ad_elastic_twist_deg": -2.9178539549866187, "difference_deg": 0.08629317788384583}

## Bracket: effect (switch minus nominal)

| switch | flap | edge | torsion | ct_rigid | cp_rigid | d_ct | d_cp |
|---|---:|---:|---:|---:|---:|---:|---:|
| pitchm1 | +0.9047 | -0.1567 | +0.0130 | +0.0465 | -0.0056 | +0.8802 | +2.7800 |
| pitchp1 | -0.9736 | +0.1539 | -0.0309 | -0.0508 | -0.0045 | -1.0183 | -2.4125 |
| rho1200 | -0.1725 | +0.0181 | +0.0540 | +0.0000 | -0.0000 | +0.2270 | +0.1386 |
| ua0 | +0.0005 | +0.0000 | +0.0002 | -0.0000 | -0.0002 | +0.0039 | +0.0062 |
| skew0 | -0.0011 | +0.0002 | -0.0026 | -0.0001 | -0.0001 | +0.0023 | -0.0354 |
| hub3 | -0.0883 | +0.0044 | +0.0529 | -0.0006 | +0.0010 | +0.2451 | +0.0593 |
| dt020 | +0.0003 | +0.0000 | -0.0003 | +0.0000 | -0.0000 | -0.0010 | +0.0012 |
| towerflex | +0.0002 | +0.0003 | -0.0034 | +0.0004 | +0.0000 | +0.0040 | +0.0725 |
| toweraero | -0.0064 | +0.0011 | -0.0005 | +0.0031 | +0.0024 | -0.0181 | -0.0373 |
| tors10 | +0.0000 | +0.0000 | +0.0001 | n/a | n/a | -0.0000 | -0.0008 |
| mu10 | +0.0000 | +0.0001 | -0.0001 | n/a | n/a | +0.0006 | +0.0023 |
| bdord12 | +0.0129 | -0.0020 | -0.0774 | n/a | n/a | +0.0325 | +0.0188 |
| bdref4 | -0.0127 | +0.0032 | +0.0040 | n/a | n/a | +0.0140 | +0.0068 |
| table0r | -0.7531 | -0.0978 | -0.3553 | n/a | n/a | -0.3922 | -0.1603 |

## Normalisation candidates (nominal), CT / CP

| candidate | rigid CT | rigid CP | flex CT | flex CP | all four within 5 % |
|---|---:|---:|---:|---:|---|
| N1_openfast | 0.8055 | 0.4874 | 0.7311 | 0.4779 | True |
| N2_R120_U | 0.8020 | 0.4826 | 0.7353 | 0.4780 | True |
| N3_Rtip_U | 0.7892 | 0.4749 | 0.7236 | 0.4704 | True |
| N4_rigidarea_U | 0.7967 | 0.4794 | 0.7305 | 0.4749 | True |
| N5_rigidarea_Ucos | 0.8055 | 0.4874 | 0.7385 | 0.4827 | True |
| N6_R120_U_rho1225 | 0.8020 | 0.4826 | 0.7353 | 0.4780 | True |

normalisation pinned: None

## Post-freeze diagnostic (added after the nominal data were read; NOT a pre-set rule, no verdict uses it): delta under each normalisation

| candidate | delta CT | gap to paper | delta CP | gap to paper |
|---|---:|---:|---:|---:|
| N1_openfast | -9.2347 | -0.2794 | -1.9477 | -0.1034 |
| N2_R120_U | -8.3123 | +0.6429 | -0.9513 | +0.8930 |
| N3_Rtip_U | -8.3123 | +0.6429 | -0.9513 | +0.8930 |
| N4_rigidarea_U | -8.3123 | +0.6429 | -0.9513 | +0.8930 |
| N5_rigidarea_Ucos | -8.3123 | +0.6429 | -0.9513 | +0.8930 |
| N6_R120_U_rho1225 | -8.3123 | +0.6429 | -0.9513 | +0.8930 |

## Values of every bracket case (flexible rows; rigid CT / CP only where the switch has its own rigid twin)

| case | flap | edge | torsion | ct_rigid | cp_rigid | d_ct | d_cp |
|---|---:|---:|---:|---:|---:|---:|---:|
| nominal | 11.8742 | -1.0123 | -2.8316 | 0.8055 | 0.4874 | -8.3123 | -0.9513 |
| pitchm1 | 12.7788 | -1.1690 | -2.8186 | 0.8520 | 0.4818 | -7.4322 | 1.8287 |
| pitchp1 | 10.9006 | -0.8584 | -2.8625 | 0.7547 | 0.4829 | -9.3306 | -3.3638 |
| rho1200 | 11.7017 | -0.9942 | -2.7776 | 0.8055 | 0.4874 | -8.0853 | -0.8127 |
| ua0 | 11.8746 | -1.0123 | -2.8313 | 0.8054 | 0.4872 | -8.3084 | -0.9451 |
| skew0 | 11.8731 | -1.0121 | -2.8341 | 0.8054 | 0.4873 | -8.3100 | -0.9867 |
| hub3 | 11.7859 | -1.0079 | -2.7786 | 0.8049 | 0.4884 | -8.0673 | -0.8920 |
| dt020 | 11.8744 | -1.0123 | -2.8319 | 0.8055 | 0.4874 | -8.3133 | -0.9500 |
| towerflex | 11.8744 | -1.0120 | -2.8350 | 0.8059 | 0.4874 | -8.3083 | -0.8788 |
| toweraero | 11.8678 | -1.0112 | -2.8320 | 0.8085 | 0.4898 | -8.3304 | -0.9886 |
| tors10 | 11.8742 | -1.0123 | -2.8315 | n/a | n/a | -8.3124 | -0.9521 |
| mu10 | 11.8742 | -1.0122 | -2.8316 | n/a | n/a | -8.3117 | -0.9489 |
| bdord12 | 11.8870 | -1.0143 | -2.9090 | n/a | n/a | -8.2798 | -0.9325 |
| bdref4 | 11.8614 | -1.0091 | -2.8275 | n/a | n/a | -8.2983 | -0.9445 |
| table0r | 11.1211 | -1.1101 | -3.1868 | n/a | n/a | -8.7045 | -1.1116 |
