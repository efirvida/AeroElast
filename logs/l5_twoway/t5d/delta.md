# L5 two-way T5d: flexible-minus-rigid delta, our BEM on both fields (percent of rigid)

OpenFAST (AeroDyn, SONATA) two-way: torque -2.717, thrust -11.780; ours two-way (N20 min-norm): torque -2.011, thrust -8.876

| case | thrust % | torque % | power % |
|---|---|---|---|
| bem_of_field | -11.173 | -2.777 | -2.777 |
| bem_our_field | -8.854 | -1.973 | -1.973 |
| our_field_with_of_twist | -10.987 | -2.498 | -2.498 |
| our_field_with_of_radius | -9.093 | -2.237 | -2.237 |
| our_field_with_of_flap | -8.804 | -1.998 | -1.998 |
| of_field_with_our_twist | -9.045 | -2.262 | -2.262 |
| of_field_with_our_radius | -10.940 | -2.515 | -2.515 |
| of_field_with_our_flap | -11.219 | -2.760 | -2.760 |
| static_bd_up4_ad_nl | -11.358 | -2.851 | -2.851 |
| static_bd_up4_ours_nl | -11.491 | -3.086 | -3.086 |
| static_bd_up4_ours_lin | -9.184 | -1.900 | -1.900 |
| static_bd_up0_ours_nl | -9.983 | -2.110 | -2.110 |

Swap one channel of our field for the OpenFAST one (pp change, thrust / torque):
- our_field_with_of_twist: -2.134 / -0.524
- our_field_with_of_radius: -0.240 / -0.264
- our_field_with_of_flap: +0.050 / -0.024

Swap one channel of the OpenFAST field for ours (pp change, thrust / torque):
- of_field_with_our_twist: +2.128 / +0.515
- of_field_with_our_radius: +0.234 / +0.263
- of_field_with_our_flap: -0.046 / +0.018

torque delta chain, ours -> OpenFAST (pp, a step = before - after, total = ours - OpenFAST): {"structure (our shell field -> BeamDyn straight, our loads)": 0.136, "cone (BeamDyn straight -> coned)": 0.977, "load (our -> AeroDyn mean loads, BeamDyn coned)": -0.235, "reference closure (BeamDyn static -> OpenFAST coupled field)": -0.074, "aero model (BEM -> AeroDyn)": -0.06, "total": 0.744}

thrust delta chain, ours -> OpenFAST (pp, a step = before - after, total = ours - OpenFAST): {"structure (our shell field -> BeamDyn straight, our loads)": 1.129, "cone (BeamDyn straight -> coned)": 1.508, "load (our -> AeroDyn mean loads, BeamDyn coned)": -0.133, "reference closure (BeamDyn static -> OpenFAST coupled field)": -0.184, "aero model (BEM -> AeroDyn)": 0.606, "total": 2.926}

Torque split (pp): {"total_gap_ours_minus_of": 0.705834560686025, "field_share(BEM our field - BEM OF field)": 0.8039491393182274, "aero_model_share(BEM OF field - AeroDyn)": -0.06043187929409832, "static_closure(ours two-way - BEM our field)": -0.037682699338104086}
Thrust split (pp): {"total_gap_ours_minus_of": 2.903521750758152, "field_share(BEM our field - BEM OF field)": 2.3198343535946737, "aero_model_share(BEM OF field - AeroDyn)": 0.6064885614588729, "static_closure(ours two-way - BEM our field)": -0.02280116429539447}
