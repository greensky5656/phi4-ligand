# Benchmark Report

Method: `gfn2-xtb`
Box padding: `4.0` A
Capping: `on`
xTB solvent: `water`
dG model: `dG_bind = interaction_scale * dE_bind + entropy_penalty`

| run | docking_affinity | dE_bind | entropy_penalty | dG_bind |
| --- | ---: | ---: | ---: | ---: |
| p00533kd_ire_g719s-t790m_3ug2-37b13a047214 | -6.606 | -69.15 | 13.20 | -9.62 |
| p00533kd_ire_g719s_2ito-cb7bd10e047f | -6.970 | -73.83 | 13.20 | -11.16 |
| p00533kd_ire_wt_2ity-bdc25ac7f373 | -6.989 | -112.56 | 13.20 | -23.95 |
| p10721kd_b49ct_d816h_3g0f-91ef6b9ccc4b | -8.351 | -125.29 | 14.80 | -26.55 |
| p10721kd_b49ct_d816v-5e237c989423 | -8.506 | -101.83 | 14.80 | -18.80 |
