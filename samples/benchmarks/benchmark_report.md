# Benchmark Report

Method: `gfn2-xtb`
Box padding: `4.0` A
Capping: `on`
xTB solvent: `water`
dG model: `dG_raw = interaction_scale * dE_gas + solvent_scale * dG_solv + strain_scale * strain + entropy`; `dG_bind = calibration_slope * dG_raw + calibration_offset`
Ligand conformers: `0`
Reference run: `p00533kd_ire_g719s-t790m_3ug2-37b13a047214`

| run | docking_affinity | experimental | dE_gas | dG_solv | strain | entropy | dG_raw | dG_bind | ddG_bind | experimental_ddG |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| p00533kd_ire_g719s-t790m_3ug2-37b13a047214 | -6.606 |  | -69.84 | 0.68 | 0.00 | 13.20 | -9.62 | -9.62 | 0.00 |  |
| p00533kd_ire_g719s_2ito-cb7bd10e047f | -6.970 |  | -78.87 | 5.05 | 0.00 | 13.20 | -11.16 | -11.16 | -1.54 |  |
| p00533kd_ire_wt_2ity-bdc25ac7f373 | -6.989 |  | -74.92 | -37.64 | 0.00 | 13.20 | -23.95 | -23.95 | -14.32 |  |
| p10721kd_b49ct_d816h_3g0f-91ef6b9ccc4b | -8.351 |  | -78.19 | -47.10 | 0.00 | 14.80 | -26.55 | -26.55 | -16.92 |  |
| p10721kd_b49ct_d816v-5e237c989423 | -8.506 |  | -71.97 | -29.86 | 0.00 | 14.80 | -18.80 | -18.80 | -9.18 |  |
| p10721kd_b49ct_v560d-b10a61086766 | -8.495 |  | -76.57 | -44.56 | 0.00 | 14.80 | -25.17 | -25.17 | -15.55 |  |
| p10721kd_b49ct_v560d-t670i-1bab0d852355 | -8.802 |  | -77.29 | -21.73 | 0.00 | 14.80 | -17.88 | -17.88 | -8.26 |  |
| p10721kd_b49ct_wt_3g0e-d9d2a615a73c | -8.654 |  | -77.50 | -36.12 | 0.00 | 14.80 | -22.69 | -22.69 | -13.07 |  |
