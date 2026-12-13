# Example 3: tables of the calibration and of the sensitivity analysis

Printed by `calibrate.jl report` from the files of this directory. Deviations are root
mean squares in the unit of each curve, before -> after calibration. The objective is
the concentrated likelihood, with the prior on the acidity factor. Calibrations run at a relative solver tolerance of 1e-4. The profile interval
of a parameter lies between the nearest points of its grid that are above the 95 %
threshold. Sobol indices are on the weighted sum of squares of each curve, then on the
objective (`total`).

| Variant | Free parameters | Objective | AIC | BIC | Eh (mV) | H (mmol) | Co (%) | Fe (mg/L) | S0 (mmol) | Acidity factor | Co in FeS-alt (mg/kg) | S0 fraction of the acid pathway | Co in other carriers (mg/kg) | Co in the oxidised pool (mg/kg) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| G_bio_carriers | 10 | 236.2 | 264.2 | 297.0 | 41.2 -> 19.3 | 110 -> 21.1 | 11 -> 1.6 | 709 -> 90 | 8.36 -> 11.3 | 3.09 (1.01 to 9.46) | - | 0 (bound) | 9.2 (5.3 to 13.1) | - |
| G_bio_corrected | 9 | 240.6 | 266.6 | 297.0 | 48.3 -> 17.7 | 133 -> 20.3 | 10.3 -> 2.62 | 906 -> 74.4 | 9.22 -> 4.12 | 4.28 (1.61 to 11.4) | 96 (bound) | 0 (bound) | - | - |
| G_bio_carriers_reconciled | 11 | 238.4 | 268.4 | 303.5 | 43.2 -> 20 | 94.8 -> 21.1 | 11.8 -> 1.79 | 587 -> 101 | 1.6 -> 2.54 | 4.98 (1.9 to 13.1) | 21.4 (6.21 to 35.5) | 0 (bound) | 9.64 (3.83 to 15.4) | - |
| G_bio_two_pools_high | 10 | 244.1 | 270.1 | 300.5 | 23 -> 59.6 | 50.3 -> 13.8 | 8.68 -> 4 | 423 -> 27.6 | 27.9 -> 2.56 | 17.6 (5.36 to 20) | - | 1 (bound) | - | 45.6 (40 to 51.2) |
| G_bio_reconciled | 9 | 244.7 | 270.7 | 301.2 | 18.8 -> 25.1 | 30.5 -> 16.4 | 7.63 -> 2.14 | 218 -> 108 | 11 -> 5.17 | 20 (bound) | 17.3 (13.5 to 21.2) | 0 (bound) | - | - |
| G_bio_two_pools_n05 | 10 | 243.2 | 271.2 | 304.0 | 34.9 -> 50.2 | 157 -> 14.2 | 5.84 -> 3.16 | 1.44e+03 -> 41.1 | 23.4 -> 3.13 | 20 (bound) | - | 1 (bound) | - | 52.4 (46.8 to 57.9) |
| G_bio_two_pools | 10 | 243.6 | 271.6 | 304.4 | 23.3 -> 58.7 | 39.8 -> 14.1 | 8.36 -> 3.8 | 324 -> 29 | 22.2 -> 3.68 | 17.4 (5.21 to 20) | - | 1 (bound) | - | 46.7 (41 to 52.4) |
| G_bio_two_pools_low | 10 | 243.8 | 271.8 | 304.6 | 23.9 -> 57.9 | 29.9 -> 14.6 | 8.04 -> 3.64 | 224 -> 30.1 | 16.2 -> 4.58 | 17.4 (5.16 to 20) | - | 1 (bound) | - | 47.7 (41.9 to 53.6) |
| G_two_pools | 9 | 246.5 | 272.5 | 303.0 | 43.2 -> 56.3 | 38.6 -> 14.5 | 16.5 -> 3.56 | 348 -> 32.5 | 9.62 -> 8.15 | 12.3 (4.18 to 20) | - | 1 (bound) | - | 47.1 (39.8 to 54.5) |
| G_bio_constant_carriers | 10 | 245.2 | 273.2 | 306.0 | 32.7 -> 31.3 | 17.2 -> 17.6 | 6.9 -> 2.03 | 92.3 -> 89.6 | 28.6 -> 0.00695 | 4.32 (1.06 to 17.6) | - | 0.0613 (0 to 0.395) | 5.76 (1.24 to 10.3) | - |
| G_bio_corrected_dh0 | 9 | 251.7 | 277.7 | 308.1 | 42.8 -> 19.4 | 113 -> 21 | 10.7 -> 2.65 | 751 -> 89.2 | 8.55 -> 5.69 | 4.01 (1.41 to 11.4) | 96 (bound) | 0 (bound) | - | - |
| G_bio_constant | 9 | 252.9 | 278.9 | 309.4 | 47.5 -> 32.7 | 103 -> 17.2 | 10 -> 2.5 | 649 -> 92.4 | 8.65 -> 0.00829 | 6.61 (1.72 to 20) | 40.3 (23.1 to 57.6) | 0.0574 (0 to 0.389) | - | - |
| G_bio | 9 | 253.8 | 279.8 | 310.3 | 41.2 -> 20.2 | 110 -> 21.3 | 10.8 -> 2.61 | 709 -> 94.8 | 8.36 -> 3.68 | 4.4 (1.63 to 11.9) | 96 (bound) | 0 (bound) | - | - |
| G_cu | 9 | 254.9 | 280.9 | 311.3 | 46.6 -> 45.9 | 97.3 -> 15.9 | 3.18 -> 2.79 | 491 -> 70.5 | 24.7 -> 0.788 | 4.83 (1.29 to 18) | 15.8 (0.388 to 31.3) | 0 (bound) | - | - |
| J_bio_constant_dh131 | 9 | 289.7 | 315.7 | 346.2 | 47.1 -> 38.3 | 143 -> 21.4 | 8.98 -> 2.18 | 978 -> 162 | 10.4 -> 5.17 | 20 (bound) | 19 (12.6 to 25.4) | 0 (bound) | - | - |
| G_cu_n028 | 9 | 293.3 | 319.3 | 349.7 | 45.2 -> 22.4 | 102 -> 27.6 | 9.4 -> 2.8 | 616 -> 174 | 9.85 -> 27.5 | 10.6 (2.55 to 20) | 95.4 (90.1 to 96) | 0 (bound) | - | - |
| J_bio_constant | 9 | 312.8 | 338.8 | 369.3 | 46 -> 44.4 | 154 -> 19.9 | 8.55 -> 2.01 | 1.18e+03 -> 299 | 11.2 -> 1.48 | 17.9 (6.39 to 20) | 18.1 (12.1 to 24.2) | 0 (bound) | - | - |
| G | 8 | 321.3 | 345.3 | 373.5 | 61.4 -> 51 | 112 -> 28.6 | 12.4 -> 2.51 | 860 -> 181 | 4.09 -> 0.00622 | 20 (bound) | 95.4 (34.8 to 96) | 0.268 (0 to 0.795) | - | - |
| J_cu_n028 | 9 | 323.2 | 349.2 | 379.6 | 43.9 -> 68.8 | 151 -> 19.8 | 7.81 -> 2.53 | 1.05e+03 -> 239 | 12.8 -> 14.2 | 8.67 (2.06 to 20) | 12.8 (5.07 to 20.5) | 0 (bound) | - | - |
| J_cu | 9 | 324.1 | 350.1 | 380.5 | 48.2 -> 67.5 | 134 -> 19.4 | 3.02 -> 2.58 | 545 -> 243 | 25.6 -> 13.8 | 8.85 (2.1 to 20) | 13.5 (5.55 to 21.4) | 0 (bound) | - | - |
| J_bio | 9 | 333.6 | 359.6 | 390.1 | 41.2 -> 34.2 | 158 -> 16.6 | 9.12 -> 2.53 | 1.24e+03 -> 560 | 11 -> 1.89 | 20 (bound) | 22.2 (15.7 to 28.6) | 0 (bound) | - | - |
| J_bio_constant_corrected | 9 | 346.8 | 372.8 | 403.2 | 48.2 -> 37.8 | 199 -> 13.7 | 7.63 -> 2.48 | 1.69e+03 -> 984 | 13.1 -> 0.0406 | 6.32 (1.56 to 20) | 30.4 (18.3 to 42.5) | 0.027 (0 to 0.335) | - | - |
| J_r100 | 8 | 372.1 | 396.1 | 424.2 | 53.4 -> 42.6 | 165 -> 38 | 10.6 -> 2.51 | 1.37e+03 -> 638 | 7.3 -> 0.039 | 20 (bound) | 94.7 (32.6 to 96) | 0.26 (0 to 0.784) | - | - |
| J | 8 | 372.9 | 396.9 | 425.1 | 51.3 -> 42.5 | 162 -> 36.6 | 10.3 -> 2.51 | 1.51e+03 -> 681 | 7.94 -> 0.0364 | 20 (bound) | 95.7 (28.5 to 96) | 0.262 (0 to 0.796) | - | - |
| J_r10 | 8 | 373.1 | 397.1 | 425.2 | 51.4 -> 42.6 | 162 -> 36.8 | 10.3 -> 2.53 | 1.5e+03 -> 674 | 7.89 -> 0.46 | 20 (bound) | 96 (bound) | 0.252 (0 to 0.937) | - | - |
| J_bio_constant_dh45 | 9 | 376.0 | 402.0 | 432.5 | 43.5 -> 48.3 | 200 -> 13.5 | 7.12 -> 2.54 | 1.97e+03 -> 1.67e+03 | 14.1 -> 0.11 | 6.97 (1.69 to 20) | 30 (15.7 to 44.4) | 0.0285 (0 to 0.34) | - | - |

Solids at day 24:

| Variant | Pyrite dissolved (%) | FeS-alt dissolved (%) | by the acid (mmol) | by ferric iron (mmol) | Sulfide dissolved (%) | S0 formed (mmol) | H2S exported (mmol) | K (mmol/kg) | Oxidised pool dissolved (%) |
|---|---|---|---|---|---|---|---|---|---|
| G_bio_carriers | 57 | 44 | 25.8 | 4.6 | 46 | 22.6 | 25.8 | 0.029 | 0 |
| G_bio_corrected | 49 | 52 | 36.2 | 0.1 | 45 | 15.4 | 36.2 | 0.113 | 0 |
| G_bio_carriers_reconciled | 37 | 93 | 21.9 | 0.0 | 35 | 13.8 | 21.9 | 0.0457 | 0 |
| G_bio_two_pools_high | 1 | 9 | 2.7 | 5.7 | 5 | 8.7 | 0.0 | 0.831 | 100 |
| G_bio_reconciled | 45 | 100 | 23.6 | 0.0 | 40 | 16.4 | 23.6 | 0.0557 | 0 |
| G_bio_two_pools_n05 | 1 | 11 | 7.7 | 0.1 | 5 | 8.1 | 0.0 | 0.351 | 95 |
| G_bio_two_pools | 1 | 10 | 1.9 | 5.3 | 5 | 7.6 | 0.0 | 0.777 | 99 |
| G_bio_two_pools_low | 1 | 14 | 1.1 | 5.2 | 4 | 6.7 | 0.0 | 0.733 | 99 |
| G_two_pools | 1 | 4 | 2.7 | 0.1 | 2 | 3.1 | 0.0 | 0.692 | 98 |
| G_bio_constant_carriers | 23 | 91 | 63.0 | 0.1 | 48 | 11.3 | 59.2 | 0.0619 | 0 |
| G_bio_corrected_dh0 | 54 | 51 | 35.2 | 0.1 | 47 | 17.0 | 35.2 | 0.0466 | 0 |
| G_bio_constant | 24 | 93 | 64.7 | 0.1 | 49 | 11.3 | 61.0 | 0.0626 | 0 |
| G_bio | 47 | 52 | 36.0 | 0.3 | 44 | 14.9 | 36.0 | 0.0359 | 0 |
| G_cu | 38 | 100 | 69.2 | 0.0 | 59 | 12.1 | 69.2 | 0.336 | 0 |
| J_bio_constant_dh131 | 40 | 100 | 65.6 | 3.9 | 60 | 16.4 | 65.6 | 0.0025 | 0 |
| G_cu_n028 | 100 | 33 | 15.6 | 7.4 | 63 | 38.8 | 15.6 | 0.249 | 0 |
| J_bio_constant | 41 | 100 | 69.5 | 0.0 | 60 | 12.8 | 69.5 | 0.00261 | 0 |
| G | 1 | 59 | 41.0 | 0.0 | 24 | 11.3 | 30.0 | 0.23 | 0 |
| J_cu_n028 | 41 | 100 | 56.7 | 12.8 | 60 | 25.5 | 56.7 | 0.0025 | 0 |
| J_cu | 41 | 100 | 57.2 | 12.3 | 60 | 25.1 | 57.2 | 0.00248 | 0 |
| J_bio | 42 | 100 | 69.5 | 0.0 | 61 | 13.2 | 69.5 | 0.00253 | 0 |
| J_bio_constant_corrected | 30 | 99 | 69.0 | 0.1 | 55 | 11.2 | 67.1 | 0.00282 | 0 |
| J_r100 | 2 | 59 | 41.2 | 0.1 | 24 | 11.2 | 30.5 | 0.00634 | 0 |
| J | 2 | 59 | 40.7 | 0.1 | 24 | 11.2 | 30.0 | 0.00416 | 0 |
| J_r10 | 2 | 58 | 39.9 | 0.3 | 24 | 10.8 | 29.8 | 0.00439 | 0 |
| J_bio_constant_dh45 | 30 | 99 | 68.6 | 0.1 | 54 | 11.4 | 66.7 | 0.00344 | 0 |

Estimated uncertainty of each curve (reading error times its scale factor):

| Variant | Eh (mV) | H (mmol) | Co (%) | Fe (mg/L) | S0 (mmol) |
|---|---|---|---|---|---|
| G_bio_carriers | 19.3 (x1.9) | 21.1 (x4.8) | 1.6 (x1.8) | 111 (x3.8) | 10 (x1.0) |
| G_bio_corrected | 17.7 (x1.8) | 20.3 (x4.6) | 2.62 (x2.9) | 91.9 (x3.1) | 10 (x1.0) |
| G_bio_carriers_reconciled | 20 (x2.0) | 21.1 (x4.8) | 1.79 (x2.0) | 110 (x3.7) | 10 (x1.0) |
| G_bio_two_pools_high | 59.6 (x6.0) | 13.8 (x3.1) | 4 (x4.4) | 29.6 (x1.0) | 10 (x1.0) |
| G_bio_reconciled | 25.1 (x2.5) | 16.4 (x3.7) | 2.14 (x2.4) | 108 (x3.6) | 10 (x1.0) |
| G_bio_two_pools_n05 | 50.2 (x5.0) | 14.2 (x3.2) | 3.16 (x3.5) | 40.7 (x1.4) | 10 (x1.0) |
| G_bio_two_pools | 58.7 (x5.9) | 14.1 (x3.2) | 3.8 (x4.2) | 29.7 (x1.0) | 10 (x1.0) |
| G_bio_two_pools_low | 57.9 (x5.8) | 14.6 (x3.3) | 3.64 (x4.0) | 30.6 (x1.0) | 10 (x1.0) |
| G_two_pools | 56.3 (x5.6) | 14.5 (x3.3) | 3.56 (x4.0) | 35 (x1.2) | 10 (x1.0) |
| G_bio_constant_carriers | 31.3 (x3.1) | 17.6 (x4.0) | 2.03 (x2.3) | 88 (x3.0) | 10 (x1.0) |
| G_bio_corrected_dh0 | 19.4 (x1.9) | 21 (x4.8) | 2.65 (x2.9) | 106 (x3.6) | 10 (x1.0) |
| G_bio_constant | 32.7 (x3.3) | 17.2 (x3.9) | 2.5 (x2.8) | 87.5 (x3.0) | 10 (x1.0) |
| G_bio | 20.2 (x2.0) | 21.3 (x4.8) | 2.61 (x2.9) | 109 (x3.7) | 10 (x1.0) |
| G_cu | 45.9 (x4.6) | 15.9 (x3.6) | 2.79 (x3.1) | 62.8 (x2.1) | 10 (x1.0) |
| J_bio_constant_dh131 | 38.3 (x3.8) | 21.4 (x4.9) | 2.18 (x2.4) | 174 (x5.9) | 10 (x1.0) |
| G_cu_n028 | 22.4 (x2.2) | 27.6 (x6.3) | 2.8 (x3.1) | 169 (x5.7) | 10 (x1.0) |
| J_bio_constant | 44.4 (x4.4) | 19.9 (x4.5) | 2.01 (x2.2) | 326 (x11.0) | 10 (x1.0) |
| G | 51 (x5.1) | 28.6 (x6.5) | 2.51 (x2.8) | 196 (x6.6) | 10 (x1.0) |
| J_cu_n028 | 68.8 (x6.9) | 19.8 (x4.5) | 2.53 (x2.8) | 216 (x7.3) | 10 (x1.0) |
| J_cu | 67.5 (x6.7) | 19.4 (x4.4) | 2.58 (x2.9) | 225 (x7.6) | 10 (x1.0) |
| J_bio | 34.2 (x3.4) | 16.6 (x3.8) | 2.53 (x2.8) | 691 (x23.3) | 10 (x1.0) |
| J_bio_constant_corrected | 37.8 (x3.8) | 13.7 (x3.1) | 2.48 (x2.8) | 1.13e+03 (x38.1) | 10 (x1.0) |
| J_r100 | 42.6 (x4.3) | 38 (x8.6) | 2.51 (x2.8) | 671 (x22.6) | 10 (x1.0) |
| J | 42.5 (x4.2) | 36.6 (x8.3) | 2.51 (x2.8) | 715 (x24.1) | 10 (x1.0) |
| J_r10 | 42.6 (x4.3) | 36.8 (x8.4) | 2.53 (x2.8) | 707 (x23.9) | 10 (x1.0) |
| J_bio_constant_dh45 | 48.3 (x4.8) | 13.5 (x3.1) | 2.54 (x2.8) | 1.9e+03 (x64.0) | 10 (x1.0) |

Oxidation of ferrous iron and consumption of ferric iron by the sulfides, mg/L/h, at days 1, 5, 10, 15, 20:

| Variant | Oxidation by oxygen | Biological oxidation | Oxidation catalysed by copper | Ferric iron released by the oxidised pool | Ferric iron consumed by the pyrite | by the altered sulfides | Net | log10 Fe(III)/Fe(II) |
|---|---|---|---|---|---|---|---|---|
| G_bio_carriers | 1.1, 0.91, 0.45, 0.085, 0.0064 | 5.5, 7.8, 12, 19, 29 | 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0 | 3.4, 4.6, 6.9, 13, 23 | 0.13, 0.17, 0.24, 0.45, 0.87 | 3.1, 3.9, 5.5, 6.2, 4.9 | -1.09 to 1.26 |
| G_bio_corrected | 1.6, 1.1, 0.45, 0.041, 0.0027 | 4.9, 7, 11, 17, 25 | 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0 | 2.2, 3.3, 5.2, 11, 21 | 0.0028, 0.004, 0.0058, 0.012, 0.023 | 4.2, 4.8, 6.2, 5.7, 4.1 | -1.09 to 1.48 |
| G_bio_carriers_reconciled | 1.8, 1.4, 0.71, 0.13, 0.0074 | 4.1, 5.9, 9.3, 15, 22 | 0, 0, 0, 0, 0 | -0, -0, -0, -0, -0 | 2.4, 3.4, 5, 9.3, 18 | 0.00087, 0.001, 0.0011, 0.0015, 0.0022 | 3.6, 4, 5, 5.4, 3.2 | -1.09 to 1.23 |
| G_bio_two_pools_high | 5.6, 3.3, 2.2, 1.7, 1.4 | 0.017, 0.024, 0.038, 0.061, 0.095 | 0, 0, 0, 0, 0 | 18, 13, 8.1, 4.2, 1.6 | 0.18, 0.26, 0.23, 0.19, 0.16 | 0.51, 0.74, 0.66, 0.54, 0.45 | 23, 15, 9.5, 5.3, 2.5 | -1.09 to -0.14 |
| G_bio_reconciled | 8.2, 5.8, 2.3, 0.53, 0.049 | 4.1, 5.9, 9.2, 14, 22 | 0, 0, 0, 0, 0 | -0, -0, -0, -0, -0 | 3.9, 6.2, 7.7, 11, 19 | 0.00084, 0.00021, 0, 0, 0 | 8.5, 5.5, 3.8, 3.9, 2.9 | -1.09 to 1.09 |
| G_bio_two_pools_n05 | 6.1, 2.9, 1.7, 1.2, 0.96 | 0.017, 0.024, 0.038, 0.06, 0.095 | 0, 0, 0, 0, 0 | 15, 12, 8.7, 6, 3.7 | 0.18, 0.29, 0.31, 0.28, 0.24 | 0.0045, 0.0073, 0.0075, 0.0067, 0.0058 | 21, 15, 10, 7, 4.5 | -1.09 to 0.00 |
| G_bio_two_pools | 5.5, 3.2, 2.2, 1.7, 1.3 | 0.017, 0.025, 0.038, 0.06, 0.095 | 0, 0, 0, 0, 0 | 19, 14, 9.1, 5.1, 2.3 | 0.18, 0.26, 0.24, 0.2, 0.17 | 0.47, 0.68, 0.62, 0.51, 0.43 | 24, 17, 10, 6.1, 3.1 | -1.09 to -0.13 |
| G_bio_two_pools_low | 5.5, 3.1, 2.1, 1.6, 1.3 | 0.017, 0.024, 0.038, 0.061, 0.095 | 0, 0, 0, 0, 0 | 20, 15, 10, 6, 2.9 | 0.18, 0.26, 0.24, 0.2, 0.17 | 0.46, 0.67, 0.61, 0.5, 0.42 | 25, 18, 11, 7, 3.7 | -1.09 to -0.13 |
| G_two_pools | 4.1, 2.5, 1.6, 1.1, 0.89 | 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0 | 17, 13, 9.1, 5.6, 2.9 | 0.2, 0.29, 0.28, 0.25, 0.22 | 0.0041, 0.006, 0.0058, 0.0051, 0.0044 | 21, 16, 10, 6.5, 3.6 | -1.09 to -0.19 |
| G_bio_constant_carriers | 1.4, 0.64, 0.22, 0.059, 0.017 | 11, 11, 10, 10, 10 | 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0 | 1.7, 3.1, 4.5, 6, 7.2 | 0.0036, 0.0055, 0.0062, 0.0062, 0.0053 | 10, 8.1, 6.2, 4.4, 3 | -1.09 to 0.73 |
| G_bio_corrected_dh0 | 1.5, 1.2, 0.55, 0.085, 0.0052 | 5.1, 7.4, 12, 18, 27 | 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0 | 2.9, 4.1, 6.1, 12, 22 | 0.0039, 0.0052, 0.0074, 0.014, 0.027 | 3.7, 4.5, 6, 6.3, 4.6 | -1.09 to 1.34 |
| G_bio_constant | 2.1, 0.92, 0.29, 0.077, 0.021 | 11, 11, 11, 10, 10 | 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0 | 1.7, 3.2, 4.6, 6.2, 7.3 | 0.0037, 0.0057, 0.0063, 0.0061, 0.005 | 11, 8.4, 6.2, 4.4, 2.9 | -1.09 to 0.78 |
| G_bio | 1.6, 1.3, 0.63, 0.1, 0.0058 | 4.6, 6.6, 10, 16, 24 | 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0 | 2.5, 3.5, 5.2, 9.9, 20 | 0.0074, 0.0097, 0.014, 0.025, 0.05 | 3.8, 4.4, 5.8, 6.3, 4.3 | -1.09 to 1.30 |
| G_cu | 1.7, 0.8, 0.49, 0.3, 0.18 | 0, 0, 0, 0, 0 | 18, 18, 15, 12, 9.6 | 0, 0, 0, 0, 0 | 5.1, 9.4, 9.3, 8.4, 7.5 | 0.0033, 0.0046, 0.003, 0.0015, 0.00057 | 15, 9.1, 5.9, 4.2, 2.3 | -1.09 to -0.06 |
| J_bio_constant_dh131 | 7.1, 3.5, 0.57, 0.083, 0.059 | 14, 14, 14, 13, 13 | 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0 | 3.4, 4.4, 7.3, 12, 12 | 1.2, 0.84, 0.44, 0.013, 5.2e-14 | 16, 12, 6.7, 1.7, 1.4 | -1.09 to 0.95 |
| G_cu_n028 | 3.5, 2.9, 1.8, 0.43, 0.014 | 0, 0, 0, 0, 0 | 45, 45, 36, 18, 3.2 | 0, 0, 0, 0, 0 | 41, 41, 30, 11, 0 | 0.27, 0.35, 0.46, 0.7, 1.5 | 7.2, 6.5, 6.8, 6.6, 1.7 | -1.09 to 0.80 |
| J_bio_constant | 6.9, 3.3, 0.27, 0.055, 0.043 | 14, 14, 14, 13, 13 | 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0 | 3.1, 4, 8.2, 12, 12 | 0.0051, 0.0031, 0.0011, 2e-16, 2e-16 | 18, 13, 5.8, 1.4, 1.3 | -1.09 to 1.08 |
| G | 6.6, 4.2, 3.1, 2.6, 2.2 | 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0 | 0.13, 0.18, 0.2, 0.2, 0.2 | 0.0031, 0.0041, 0.0039, 0.0035, 0.0031 | 6.5, 4, 2.9, 2.4, 2 | -1.09 to -0.33 |
| J_cu_n028 | 0.46, 0.12, 0.041, 0.027, 0.024 | 0, 0, 0, 0, 0 | 38, 21, 13, 10, 10 | 0, 0, 0, 0, 0 | 5.7, 8.2, 9.3, 9.5, 9.1 | 4.7, 3.3, 0.64, -2.1e-13, 2.1e-13 | 28, 9.7, 2.8, 1, 0.97 | -1.09 to 1.01 |
| J_cu | 0.96, 0.12, 0.041, 0.024, 0.021 | 0, 0, 0, 0, 0 | 43, 21, 13, 11, 10 | 0, 0, 0, 0, 0 | 4.3, 8.2, 9.3, 9.7, 9.4 | 3.4, 3.3, 0.85, 0, 0 | 36, 9.9, 3.2, 1.2, 1 | -1.09 to 1.04 |
| J_bio | 9.5, 9.2, 4.2, 0.72, 0.041 | 3.6, 5.2, 8.2, 13, 19 | 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0 | 3.6, 4, 5, 8.1, 17 | 0.0048, 0.003, 0.0014, 0.00021, -2e-16 | 9.5, 10, 7.4, 5.5, 2.5 | -1.09 to 1.41 |
| J_bio_constant_corrected | 2.1, 1.1, 0.42, 0.1, 0.037 | 12, 12, 12, 12, 12 | 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0 | 2.2, 3.9, 5.4, 7.6, 9.4 | 0.0057, 0.0076, 0.0069, 0.0056, 0.0032 | 12, 9.2, 7, 4.3, 2.3 | -1.09 to 1.14 |
| J_r100 | 6.6, 4.3, 3.2, 2.7, 2.4 | 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0 | 0.21, 0.29, 0.33, 0.35, 0.37 | 0.0051, 0.0066, 0.0065, 0.0061, 0.0057 | 6.4, 4, 2.9, 2.4, 2 | -1.09 to 0.15 |
| J | 6.6, 4.2, 3.2, 2.7, 2.4 | 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0 | 0.22, 0.3, 0.33, 0.36, 0.38 | 0.0053, 0.0067, 0.0067, 0.0064, 0.0059 | 6.4, 3.9, 2.9, 2.3, 2 | -1.09 to 0.18 |
| J_r10 | 6.6, 4.2, 3.2, 2.7, 2.4 | 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0 | 0.22, 0.3, 0.33, 0.36, 0.38 | 0.024, 0.03, 0.03, 0.028, 0.026 | 6.3, 3.9, 2.8, 2.3, 2 | -1.09 to 0.18 |
| J_bio_constant_dh45 | 2.3, 1.5, 0.79, 0.36, 0.15 | 12, 11, 11, 11, 11 | 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0 | 2.6, 4.6, 5.9, 7.2, 8.6 | 0.0061, 0.0084, 0.0073, 0.0054, 0.0033 | 11, 8.3, 6.3, 4.6, 2.9 | -1.09 to 1.02 |

J: objectives of the starts 373, 381, 408

| Parameter | Bounds | Value | 95 % interval, linearised | 95 % interval, profile: within | Bounded by the data (below, above) |
|---|---|---|---|---|---|
| gangue | 0.03 to 3 | 0.131 | 0.107 to 0.162 | - | - |
| acidity | 0.325 to 6.5 | 6.5 (on a bound) | - to - | - | - |
| sulfide | 0.001 to 1 | 0.001 (on a bound) | - to - | - | - |
| acid | 0.01 to 100 | 3.44 | 1.46 to 8.15 | - | - |
| ferric | 0.0001 to 1 | 0.0001 (on a bound) | - to - | - | - |
| cobalt | 0 to 96 | 95.7 | 28.5 to 96 | - | - |
| sulfur_acid | 0 to 1 | 0.262 | 0 to 0.796 | - | - |
| jarosite | 1e-05 to 1 | 0.023 | 0.000958 to 0.553 | - | - |

G: objectives of the starts 321, 324, 322

| Parameter | Bounds | Value | 95 % interval, linearised | 95 % interval, profile: within | Bounded by the data (below, above) |
|---|---|---|---|---|---|
| gangue | 0.03 to 3 | 0.241 | 0.217 to 0.268 | - | - |
| acidity | 0.325 to 6.5 | 6.5 (on a bound) | - to - | - | - |
| sulfide | 0.001 to 1 | 0.001 (on a bound) | - to - | - | - |
| goethite | 1e-05 to 0.1 | 0.00328 | 0.00162 to 0.00666 | - | - |
| acid | 0.01 to 100 | 3.47 | 1.58 to 7.64 | - | - |
| ferric | 0.0001 to 1 | 0.0001 (on a bound) | - to - | - | - |
| cobalt | 0 to 96 | 95.4 | 34.8 to 96 | - | - |
| sulfur_acid | 0 to 1 | 0.268 | 0 to 0.795 | - | - |

J_r10: objectives of the starts 373, 379, 407

| Parameter | Bounds | Value | 95 % interval, linearised | 95 % interval, profile: within | Bounded by the data (below, above) |
|---|---|---|---|---|---|
| gangue | 0.03 to 3 | 0.133 | 0.118 to 0.15 | - | - |
| acidity | 0.325 to 6.5 | 6.5 (on a bound) | - to - | - | - |
| sulfide | 0.001 to 1 | 0.001 (on a bound) | - to - | - | - |
| acid | 0.01 to 100 | 3.35 | 1.89 to 5.96 | - | - |
| ferric | 0.0001 to 1 | 0.000443 | 0.0001 to 1 | - | - |
| cobalt | 0 to 96 | 96 (on a bound) | - to - | - | - |
| sulfur_acid | 0 to 1 | 0.252 | 0 to 0.937 | - | - |
| jarosite | 1e-05 to 1 | 0.0238 | 0.00089 to 0.638 | - | - |

J_r100: objectives of the starts 372, 377, 404

| Parameter | Bounds | Value | 95 % interval, linearised | 95 % interval, profile: within | Bounded by the data (below, above) |
|---|---|---|---|---|---|
| gangue | 0.03 to 3 | 0.125 | 0.101 to 0.154 | - | - |
| acidity | 0.325 to 6.5 | 6.5 (on a bound) | - to - | - | - |
| sulfide | 0.001 to 1 | 0.001 (on a bound) | - to - | - | - |
| acid | 0.01 to 100 | 3.5 | 1.56 to 7.86 | - | - |
| ferric | 0.0001 to 1 | 0.0001 (on a bound) | - to - | - | - |
| cobalt | 0 to 96 | 94.7 | 32.6 to 96 | - | - |
| sulfur_acid | 0 to 1 | 0.26 | 0 to 0.784 | - | - |
| jarosite | 1e-05 to 1 | 0.0194 | 0.000923 to 0.406 | - | - |

J_bio: objectives of the starts 354, 334, 334

| Parameter | Bounds | Value | 95 % interval, linearised | 95 % interval, profile: within | Bounded by the data (below, above) |
|---|---|---|---|---|---|
| gangue | 0.03 to 3 | 0.112 | 0.105 to 0.118 | - | - |
| acidity | 0.325 to 6.5 | 6.5 (on a bound) | - to - | - | - |
| sulfide | 0.001 to 1 | 0.0168 | 0.0108 to 0.0261 | - | - |
| acid | 0.01 to 100 | 18.9 | 14.1 to 25.3 | - | - |
| ferric | 0.0001 to 1 | 0.0001 (on a bound) | - to - | - | - |
| cobalt | 0 to 96 | 22.2 | 15.7 to 28.6 | - | - |
| sulfur_acid | 0 to 1 | 0 (on a bound) | - to - | - | - |
| jarosite | 1e-05 to 1 | 0.147 | 0.00395 to 1 | - | - |
| biology | 1e-13 to 1e-08 | 2.13e-11 | 1.81e-11 to 2.52e-11 | - | - |

G_bio: objectives of the starts 254, 254, 258

| Parameter | Bounds | Value | 95 % interval, linearised | 95 % interval, profile: within | Bounded by the data (below, above) |
|---|---|---|---|---|---|
| gangue | 0.03 to 3 | 0.264 | 0.24 to 0.291 | 0.0949 to 0.3 | yes, yes |
| acidity | 0.325 to 6.5 | 1.43 | 0.529 to 3.87 | 0.325 to 3.08 | yes, yes |
| sulfide | 0.001 to 1 | 0.0235 | 0.00878 to 0.0631 | 0.00562 to 0.178 | yes, yes |
| goethite | 1e-05 to 0.1 | 0.00346 | 0.00294 to 0.00407 | 0.001 to 0.01 | yes, yes |
| acid | 0.01 to 100 | 2.92 | 2.42 to 3.53 | 1 to 10 | yes, yes |
| ferric | 0.0001 to 1 | 0.000282 | 0.0001 to 1 | 0.0001 to 0.01 | no, yes |
| cobalt | 0 to 96 | 96 (on a bound) | - to - | 48 to 96 | yes, no |
| sulfur_acid | 0 to 1 | 0 (on a bound) | - to - | 0 to 0.5 | no, yes |
| biology | 1e-13 to 1e-08 | 2.7e-11 | 1.6e-11 to 4.57e-11 | 1.78e-12 to 5.62e-10 | yes, yes |

Objective, sulfur coproduct (rows) against acidity factor of the oxidation (columns):

| S0 per pyrite (sulfate yield) | 1.00 | 4.47 | 20.00 |
|---|---|---|---|
| 0.16 (0.92) | 260 | 253 | 270 |
| 0.58 (0.71) | 261 | 253 | 273 |
| 1.00 (0.50) | 265 | 256 | 270 |

Sensitivity of the weighted deviation, output Eh (3072 simulations, 0 base samples lost):

| Parameter | Morris mu* | Morris sigma | Sobol first order [95 %] | Sobol total [95 %] |
|---|---|---|---|---|
| gangue | 629 | 1.1e+03 | 0.01 [-0.00, 0.02] | 0.01 [0.00, 0.01] |
| acidity | 430 | 770 | -0.00 [-0.02, 0.01] | 0.00 [0.00, 0.00] |
| sulfide | 7.69e+03 | 1.03e+04 | 0.04 [-0.03, 0.11] | 0.09 [0.05, 0.12] |
| goethite | 1.1e+04 | 1.2e+04 | 0.06 [0.00, 0.13] | 0.07 [0.05, 0.10] |
| acid | 5.44e+03 | 1.17e+04 | -0.02 [-0.09, 0.05] | 0.05 [0.03, 0.08] |
| ferric | 8.78e+03 | 9.28e+03 | 0.05 [-0.01, 0.12] | 0.11 [0.07, 0.16] |
| cobalt | 3.18 | 4.46 | -0.00 [-0.00, 0.00] | 0.00 [0.00, 0.00] |
| sulfur_acid | 0.119 | 0.187 | -0.00 [-0.00, 0.00] | 0.00 [0.00, 0.00] |
| sulfur | 549 | 1.25e+03 | -0.00 [-0.01, 0.01] | 0.00 [0.00, 0.00] |
| biology | 3.75e+04 | 2.7e+04 | 0.67 [0.44, 0.90] | 0.92 [0.77, 1.07] |

Sensitivity of the weighted deviation, output H (3072 simulations, 0 base samples lost):

| Parameter | Morris mu* | Morris sigma | Sobol first order [95 %] | Sobol total [95 %] |
|---|---|---|---|---|
| gangue | 1.04e+05 | 7.27e+04 | 0.39 [0.17, 0.65] | 0.65 [0.52, 0.80] |
| acidity | 6.13e+03 | 1.79e+04 | -0.01 [-0.04, 0.01] | 0.01 [0.00, 0.01] |
| sulfide | 9.4e+03 | 1.57e+04 | 0.03 [-0.01, 0.08] | 0.03 [0.02, 0.05] |
| goethite | 1.32e+05 | 1.09e+05 | 0.03 [-0.08, 0.14] | 0.36 [0.26, 0.50] |
| acid | 2.82e+04 | 3.75e+04 | -0.02 [-0.11, 0.06] | 0.11 [0.07, 0.16] |
| ferric | 3.8e+04 | 5.84e+04 | -0.01 [-0.06, 0.04] | 0.06 [0.04, 0.08] |
| cobalt | 29.6 | 71.5 | 0.00 [-0.00, 0.00] | 0.00 [0.00, 0.00] |
| sulfur_acid | 11 | 17.7 | 0.00 [-0.00, 0.00] | 0.00 [0.00, 0.00] |
| sulfur | 1.42e+04 | 2.03e+04 | 0.01 [-0.01, 0.03] | 0.01 [0.01, 0.02] |
| biology | 3.49e+04 | 5.32e+04 | -0.05 [-0.15, 0.03] | 0.18 [0.13, 0.24] |

Sensitivity of the weighted deviation, output Co (3072 simulations, 0 base samples lost):

| Parameter | Morris mu* | Morris sigma | Sobol first order [95 %] | Sobol total [95 %] |
|---|---|---|---|---|
| gangue | 68.2 | 120 | 0.01 [-0.00, 0.01] | 0.00 [0.00, 0.00] |
| acidity | 635 | 944 | 0.03 [0.00, 0.06] | 0.01 [0.00, 0.02] |
| sulfide | 8.77e+03 | 1.06e+04 | 0.06 [-0.01, 0.14] | 0.13 [0.09, 0.19] |
| goethite | 1.36e+03 | 2.36e+03 | 0.03 [-0.02, 0.07] | 0.02 [0.01, 0.04] |
| acid | 1.3e+04 | 2.38e+04 | 0.00 [-0.12, 0.12] | 0.12 [0.07, 0.17] |
| ferric | 1.27e+04 | 1.79e+04 | 0.02 [-0.04, 0.08] | 0.08 [0.05, 0.12] |
| cobalt | 1.29e+04 | 2e+04 | 0.01 [-0.04, 0.08] | 0.08 [0.05, 0.11] |
| sulfur_acid | 0.0778 | 0.176 | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] |
| sulfur | 1.26e+03 | 1.81e+03 | -0.01 [-0.02, 0.00] | 0.00 [0.00, 0.00] |
| biology | 3.84e+04 | 2.82e+04 | 0.67 [0.44, 0.95] | 0.93 [0.79, 1.08] |

Sensitivity of the weighted deviation, output Fe (3072 simulations, 0 base samples lost):

| Parameter | Morris mu* | Morris sigma | Sobol first order [95 %] | Sobol total [95 %] |
|---|---|---|---|---|
| gangue | 1.79e+04 | 2.63e+04 | 0.01 [-0.02, 0.03] | 0.01 [0.01, 0.02] |
| acidity | 2.36e+04 | 4.02e+04 | -0.01 [-0.06, 0.05] | 0.08 [0.05, 0.12] |
| sulfide | 8.27e+04 | 8.39e+04 | 0.28 [0.03, 0.58] | 0.59 [0.46, 0.76] |
| goethite | 1.19e+05 | 7.41e+04 | 0.16 [0.07, 0.27] | 0.18 [0.12, 0.25] |
| acid | 4.28e+04 | 3.52e+04 | 0.09 [-0.04, 0.22] | 0.25 [0.18, 0.34] |
| ferric | 1.14e+05 | 7.61e+04 | 0.03 [-0.04, 0.11] | 0.07 [0.04, 0.10] |
| cobalt | 170 | 268 | -0.00 [-0.00, 0.00] | 0.00 [0.00, 0.00] |
| sulfur_acid | 54.2 | 75.6 | -0.00 [-0.00, 0.00] | 0.00 [0.00, 0.00] |
| sulfur | 7.25e+03 | 1.18e+04 | -0.01 [-0.02, 0.01] | 0.00 [0.00, 0.01] |
| biology | 6.31e+04 | 9.43e+04 | 0.00 [-0.10, 0.10] | 0.35 [0.21, 0.52] |

Sensitivity of the weighted deviation, output S0 (3072 simulations, 0 base samples lost):

| Parameter | Morris mu* | Morris sigma | Sobol first order [95 %] | Sobol total [95 %] |
|---|---|---|---|---|
| gangue | 0.397 | 0.795 | 0.00 [-0.00, 0.01] | 0.00 [0.00, 0.01] |
| acidity | 2.23 | 4.5 | 0.01 [-0.01, 0.02] | 0.01 [0.00, 0.01] |
| sulfide | 8.19 | 11.3 | 0.02 [-0.02, 0.05] | 0.03 [0.02, 0.05] |
| goethite | 0.149 | 0.233 | 0.02 [-0.00, 0.05] | 0.03 [0.01, 0.05] |
| acid | 27.6 | 29.4 | 0.01 [-0.08, 0.10] | 0.16 [0.12, 0.23] |
| ferric | 36.5 | 31.4 | 0.10 [0.01, 0.21] | 0.19 [0.14, 0.26] |
| cobalt | 0.00627 | 0.0125 | -0.00 [-0.00, 0.00] | 0.00 [0.00, 0.00] |
| sulfur_acid | 29.3 | 36.9 | 0.02 [-0.05, 0.10] | 0.08 [0.05, 0.12] |
| sulfur | 36.6 | 27.9 | 0.04 [-0.04, 0.13] | 0.15 [0.12, 0.19] |
| biology | 48.8 | 27.4 | 0.45 [0.24, 0.66] | 0.74 [0.59, 0.91] |

Sensitivity of the weighted deviation, output total (3072 simulations, 0 base samples lost):

| Parameter | Morris mu* | Morris sigma | Sobol first order [95 %] | Sobol total [95 %] |
|---|---|---|---|---|
| gangue | 55.8 | 33.1 | 0.15 [-0.20, 0.47] | 0.08 [0.07, 0.10] |
| acidity | 26 | 39.1 | -0.04 [-0.24, 0.13] | 0.02 [0.01, 0.03] |
| sulfide | 41.2 | 38.9 | -0.00 [-0.43, 0.40] | 0.14 [0.10, 0.20] |
| goethite | 92.7 | 79.6 | 0.31 [-0.10, 0.68] | 0.11 [0.08, 0.14] |
| acid | 41.3 | 61.5 | 0.01 [-0.34, 0.31] | 0.08 [0.06, 0.11] |
| ferric | 109 | 64.8 | 0.06 [-0.28, 0.36] | 0.09 [0.07, 0.12] |
| cobalt | 25.2 | 40.1 | 0.05 [-0.10, 0.21] | 0.02 [0.01, 0.03] |
| sulfur_acid | 29.3 | 36.9 | 0.03 [-0.07, 0.14] | 0.01 [0.00, 0.01] |
| sulfur | 35.7 | 26.3 | -0.01 [-0.18, 0.17] | 0.02 [0.02, 0.03] |
| biology | 170 | 82 | 0.21 [-0.82, 1.14] | 0.72 [0.58, 0.86] |

J_bio_constant: objectives of the starts 342, 313, 416

| Parameter | Bounds | Value | 95 % interval, linearised | 95 % interval, profile: within | Bounded by the data (below, above) |
|---|---|---|---|---|---|
| gangue | 0.03 to 3 | 0.116 | 0.109 to 0.123 | - | - |
| acidity | 0.325 to 6.5 | 5.83 | 2.08 to 6.5 | - | - |
| sulfide | 0.001 to 1 | 0.013 | 0.00831 to 0.0204 | - | - |
| acid | 0.01 to 100 | 24 | 16.6 to 34.7 | - | - |
| ferric | 0.0001 to 1 | 0.0001 (on a bound) | - to - | - | - |
| cobalt | 0 to 96 | 18.1 | 12.1 to 24.2 | - | - |
| sulfur_acid | 0 to 1 | 0 (on a bound) | - to - | - | - |
| jarosite | 1e-05 to 1 | 0.171 | 0.012 to 1 | - | - |
| biology | 1e-13 to 1e-08 | 2.52e-11 | 2.21e-11 to 2.86e-11 | - | - |

G_bio_constant: objectives of the starts 293, 257, 253

| Parameter | Bounds | Value | 95 % interval, linearised | 95 % interval, profile: within | Bounded by the data (below, above) |
|---|---|---|---|---|---|
| gangue | 0.03 to 3 | 0.24 | 0.223 to 0.258 | - | - |
| acidity | 0.325 to 6.5 | 2.15 | 0.561 to 6.5 | - | - |
| sulfide | 0.001 to 1 | 0.0108 | 0.00485 to 0.0242 | - | - |
| goethite | 1e-05 to 0.1 | 0.00321 | 0.00272 to 0.00379 | - | - |
| acid | 0.01 to 100 | 7.98 | 6.32 to 10.1 | - | - |
| ferric | 0.0001 to 1 | 0.0001 (on a bound) | - to - | - | - |
| cobalt | 0 to 96 | 40.3 | 23.1 to 57.6 | - | - |
| sulfur_acid | 0 to 1 | 0.0574 | 0 to 0.389 | - | - |
| biology | 1e-13 to 1e-08 | 1.93e-11 | 1.34e-11 to 2.76e-11 | - | - |

G_bio_corrected: objectives of the starts 241, 241, 241

| Parameter | Bounds | Value | 95 % interval, linearised | 95 % interval, profile: within | Bounded by the data (below, above) |
|---|---|---|---|---|---|
| gangue | 0.03 to 3 | 0.256 | 0.236 to 0.279 | - | - |
| acidity | 0.325 to 6.5 | 1.39 | 0.522 to 3.71 | - | - |
| sulfide | 0.001 to 1 | 0.0192 | 0.00939 to 0.0392 | - | - |
| goethite | 1e-05 to 0.1 | 0.00454 | 0.00396 to 0.00521 | - | - |
| acid | 0.01 to 100 | 2.94 | 2.58 to 3.34 | - | - |
| ferric | 0.0001 to 1 | 0.0001 (on a bound) | - to - | - | - |
| cobalt | 0 to 96 | 96 (on a bound) | - to - | - | - |
| sulfur_acid | 0 to 1 | 0 (on a bound) | - to - | - | - |
| biology | 1e-13 to 1e-08 | 2.86e-11 | 1.93e-11 to 4.25e-11 | - | - |

G_bio_corrected_dh0: objectives of the starts 252, 252, 255

| Parameter | Bounds | Value | 95 % interval, linearised | 95 % interval, profile: within | Bounded by the data (below, above) |
|---|---|---|---|---|---|
| gangue | 0.03 to 3 | 0.27 | 0.244 to 0.299 | - | - |
| acidity | 0.325 to 6.5 | 1.3 | 0.459 to 3.7 | - | - |
| sulfide | 0.001 to 1 | 0.0273 | 0.0107 to 0.0696 | - | - |
| goethite | 1e-05 to 0.1 | 0.00377 | 0.00319 to 0.00446 | - | - |
| acid | 0.01 to 100 | 2.84 | 2.34 to 3.45 | - | - |
| ferric | 0.0001 to 1 | 0.00015 | 0.0001 to 1 | - | - |
| cobalt | 0 to 96 | 96 (on a bound) | - to - | - | - |
| sulfur_acid | 0 to 1 | 0 (on a bound) | - to - | - | - |
| biology | 1e-13 to 1e-08 | 3.01e-11 | 1.83e-11 to 4.95e-11 | - | - |

J_bio_constant_corrected: objectives of the starts 384, 359, 347

| Parameter | Bounds | Value | 95 % interval, linearised | 95 % interval, profile: within | Bounded by the data (below, above) |
|---|---|---|---|---|---|
| gangue | 0.03 to 3 | 0.0759 | 0.0696 to 0.0827 | - | - |
| acidity | 0.325 to 6.5 | 2.06 | 0.507 to 6.5 | - | - |
| sulfide | 0.001 to 1 | 0.00906 | 0.00459 to 0.0179 | - | - |
| acid | 0.01 to 100 | 11 | 8.82 to 13.6 | - | - |
| ferric | 0.0001 to 1 | 0.0001 (on a bound) | - to - | - | - |
| cobalt | 0 to 96 | 30.4 | 18.3 to 42.5 | - | - |
| sulfur_acid | 0 to 1 | 0.027 | 0 to 0.335 | - | - |
| jarosite | 1e-05 to 1 | 0.0159 | 0.00871 to 0.0291 | - | - |
| biology | 1e-13 to 1e-08 | 2.17e-11 | 1.68e-11 to 2.8e-11 | - | - |

J_bio_constant_dh45: objectives of the starts 390, 376, 396

| Parameter | Bounds | Value | 95 % interval, linearised | 95 % interval, profile: within | Bounded by the data (below, above) |
|---|---|---|---|---|---|
| gangue | 0.03 to 3 | 0.0615 | 0.0541 to 0.0698 | - | - |
| acidity | 0.325 to 6.5 | 2.27 | 0.549 to 6.5 | - | - |
| sulfide | 0.001 to 1 | 0.00998 | 0.00445 to 0.0224 | - | - |
| acid | 0.01 to 100 | 10.4 | 8.58 to 12.6 | - | - |
| ferric | 0.0001 to 1 | 0.0001 (on a bound) | - to - | - | - |
| cobalt | 0 to 96 | 30 | 15.7 to 44.4 | - | - |
| sulfur_acid | 0 to 1 | 0.0285 | 0 to 0.34 | - | - |
| jarosite | 1e-05 to 1 | 0.0178 | 0.0098 to 0.0323 | - | - |
| biology | 1e-13 to 1e-08 | 2.08e-11 | 1.56e-11 to 2.78e-11 | - | - |

J_bio_constant_dh131: objectives of the starts 322, 290, 290

| Parameter | Bounds | Value | 95 % interval, linearised | 95 % interval, profile: within | Bounded by the data (below, above) |
|---|---|---|---|---|---|
| gangue | 0.03 to 3 | 0.125 | 0.117 to 0.133 | - | - |
| acidity | 0.325 to 6.5 | 6.5 (on a bound) | - to - | - | - |
| sulfide | 0.001 to 1 | 0.0155 | 0.0108 to 0.0223 | - | - |
| acid | 0.01 to 100 | 18.9 | 12.6 to 28.2 | - | - |
| ferric | 0.0001 to 1 | 0.0242 | 0.000684 to 0.853 | - | - |
| cobalt | 0 to 96 | 19 | 12.6 to 25.4 | - | - |
| sulfur_acid | 0 to 1 | 0 (on a bound) | - to - | - | - |
| jarosite | 1e-05 to 1 | 0.102 | 0.0144 to 0.725 | - | - |
| biology | 1e-13 to 1e-08 | 2.52e-11 | 2.18e-11 to 2.92e-11 | - | - |

G_cu: objectives of the starts 255, 290, 307

| Parameter | Bounds | Value | 95 % interval, linearised | 95 % interval, profile: within | Bounded by the data (below, above) |
|---|---|---|---|---|---|
| gangue | 0.03 to 3 | 0.273 | 0.248 to 0.299 | - | - |
| acidity | 0.325 to 6.5 | 1.57 | 0.421 to 5.86 | - | - |
| sulfide | 0.001 to 1 | 0.0364 | 0.0202 to 0.0655 | - | - |
| goethite | 1e-05 to 0.1 | 0.00477 | 0.00344 to 0.00664 | - | - |
| acid | 0.01 to 100 | 11.5 | 10.2 to 13 | - | - |
| ferric | 0.0001 to 1 | 0.0001 (on a bound) | - to - | - | - |
| cobalt | 0 to 96 | 15.8 | 0.388 to 31.3 | - | - |
| sulfur_acid | 0 to 1 | 0 (on a bound) | - to - | - | - |
| copper | 0.1 to 1e+05 | 359 | 250 to 515 | - | - |

J_cu: objectives of the starts 351, 326, 324

| Parameter | Bounds | Value | 95 % interval, linearised | 95 % interval, profile: within | Bounded by the data (below, above) |
|---|---|---|---|---|---|
| gangue | 0.03 to 3 | 0.116 | 0.109 to 0.123 | - | - |
| acidity | 0.325 to 6.5 | 2.88 | 0.682 to 6.5 | - | - |
| sulfide | 0.001 to 1 | 0.0104 | 0.0064 to 0.0168 | - | - |
| acid | 0.01 to 100 | 18.1 | 11.9 to 27.3 | - | - |
| ferric | 0.0001 to 1 | 0.0366 | 0.00504 to 0.267 | - | - |
| cobalt | 0 to 96 | 13.5 | 5.55 to 21.4 | - | - |
| sulfur_acid | 0 to 1 | 0 (on a bound) | - to - | - | - |
| jarosite | 1e-05 to 1 | 0.0149 | 0.00836 to 0.0264 | - | - |
| copper | 0.1 to 1e+05 | 1.52e+03 | 754 to 3.05e+03 | - | - |

G_cu_n028: objectives of the starts 295, 293, 317

| Parameter | Bounds | Value | 95 % interval, linearised | 95 % interval, profile: within | Bounded by the data (below, above) |
|---|---|---|---|---|---|
| gangue | 0.03 to 3 | 0.396 | 0.359 to 0.438 | - | - |
| acidity | 0.325 to 6.5 | 3.46 | 0.828 to 6.5 | - | - |
| sulfide | 0.001 to 1 | 0.333 | 0.261 to 0.424 | - | - |
| goethite | 1e-05 to 0.1 | 0.0046 | 0.00374 to 0.00566 | - | - |
| acid | 0.01 to 100 | 1.1 | 0.813 to 1.48 | - | - |
| ferric | 0.0001 to 1 | 0.00832 | 0.00238 to 0.0291 | - | - |
| cobalt | 0 to 96 | 95.4 | 90.1 to 96 | - | - |
| sulfur_acid | 0 to 1 | 0 (on a bound) | - to - | - | - |
| copper | 0.001 to 1e+03 | 6.42 | 5.32 to 7.75 | - | - |

J_cu_n028: objectives of the starts 353, 324, 323

| Parameter | Bounds | Value | 95 % interval, linearised | 95 % interval, profile: within | Bounded by the data (below, above) |
|---|---|---|---|---|---|
| gangue | 0.03 to 3 | 0.116 | 0.109 to 0.123 | - | - |
| acidity | 0.325 to 6.5 | 2.82 | 0.67 to 6.5 | - | - |
| sulfide | 0.001 to 1 | 0.0105 | 0.00642 to 0.0173 | - | - |
| acid | 0.01 to 100 | 19.2 | 12.5 to 29.5 | - | - |
| ferric | 0.0001 to 1 | 0.0393 | 0.00571 to 0.271 | - | - |
| cobalt | 0 to 96 | 12.8 | 5.07 to 20.5 | - | - |
| sulfur_acid | 0 to 1 | 0 (on a bound) | - to - | - | - |
| jarosite | 1e-05 to 1 | 0.0149 | 0.0083 to 0.0268 | - | - |
| copper | 0.001 to 1e+03 | 13.5 | 6.55 to 27.8 | - | - |

G_bio_carriers: objectives of the starts 236, 236, 236

| Parameter | Bounds | Value | 95 % interval, linearised | 95 % interval, profile: within | Bounded by the data (below, above) |
|---|---|---|---|---|---|
| gangue | 0.03 to 3 | 0.274 | 0.248 to 0.303 | - | - |
| acidity | 0.325 to 6.5 | 1 | 0.328 to 3.08 | - | - |
| sulfide | 0.001 to 1 | 0.0335 | 0.0148 to 0.0758 | - | - |
| goethite | 1e-05 to 0.1 | 0.00349 | 0.00293 to 0.00416 | - | - |
| acid | 0.01 to 100 | 1.97 | 1.41 to 2.77 | - | - |
| ferric | 0.0001 to 1 | 0.00506 | 0.000502 to 0.0511 | - | - |
| sulfur_acid | 0 to 1 | 0 (on a bound) | - to - | - | - |
| biology | 1e-13 to 1e-08 | 3.19e-11 | 2.08e-11 to 4.92e-11 | - | - |
| carriers | 0.5 to 44 | 9.2 | 5.3 to 13.1 | - | - |
| carrier_rate | 0.001 to 1e+03 | 256 | 44.5 to 1e+03 | - | - |

G_bio_constant_carriers: objectives of the starts 245, 281, 280

| Parameter | Bounds | Value | 95 % interval, linearised | 95 % interval, profile: within | Bounded by the data (below, above) |
|---|---|---|---|---|---|
| gangue | 0.03 to 3 | 0.242 | 0.227 to 0.258 | - | - |
| acidity | 0.325 to 6.5 | 1.41 | 0.345 to 5.72 | - | - |
| sulfide | 0.001 to 1 | 0.0113 | 0.00781 to 0.0162 | - | - |
| goethite | 1e-05 to 0.1 | 0.00324 | 0.00277 to 0.00378 | - | - |
| acid | 0.01 to 100 | 7.4 | 6.36 to 8.61 | - | - |
| ferric | 0.0001 to 1 | 0.0001 (on a bound) | - to - | - | - |
| sulfur_acid | 0 to 1 | 0.0613 | 0 to 0.395 | - | - |
| biology | 1e-13 to 1e-08 | 1.91e-11 | 1.69e-11 to 2.16e-11 | - | - |
| carriers | 0.5 to 40.3 | 5.76 | 1.24 to 10.3 | - | - |
| carrier_rate | 0.001 to 1e+03 | 398 | 0.539 to 1e+03 | - | - |

G_two_pools: objectives of the starts 267, 252, 247

| Parameter | Bounds | Value | 95 % interval, linearised | 95 % interval, profile: within | Bounded by the data (below, above) |
|---|---|---|---|---|---|
| gangue | 0.03 to 3 | 0.294 | 0.274 to 0.315 | - | - |
| acidity | 0.325 to 6.5 | 4 | 1.36 to 6.5 | - | - |
| sulfide | 0.001 to 1 | 0.0012 | 0.001 to 1 | - | - |
| goethite | 1e-05 to 0.1 | 0.00922 | 0.00687 to 0.0124 | - | - |
| acid | 0.01 to 100 | 0.178 | 0.01 to 100 | - | - |
| ferric | 0.0001 to 1 | 0.0001 (on a bound) | - to - | - | - |
| sulfur_acid | 0 to 1 | 1 (on a bound) | - to - | - | - |
| cobalt_oxidised | 0 to 72.9 | 47.1 | 39.8 to 54.5 | - | - |
| oxidised | 1e-05 to 100 | 0.728 | 0.603 to 0.88 | - | - |

G_bio_two_pools: objectives of the starts 262, 250, 244

| Parameter | Bounds | Value | 95 % interval, linearised | 95 % interval, profile: within | Bounded by the data (below, above) |
|---|---|---|---|---|---|
| gangue | 0.03 to 3 | 0.29 | 0.273 to 0.308 | - | - |
| acidity | 0.325 to 6.5 | 5.65 | 1.69 to 6.5 | - | - |
| sulfide | 0.001 to 1 | 0.001 (on a bound) | - to - | - | - |
| goethite | 1e-05 to 0.1 | 0.00935 | 0.00787 to 0.0111 | - | - |
| acid | 0.01 to 100 | 0.13 | 0.01 to 100 | - | - |
| ferric | 0.0001 to 1 | 0.0106 | 0.0001 to 1 | - | - |
| sulfur_acid | 0 to 1 | 1 (on a bound) | - to - | - | - |
| biology | 1e-13 to 1e-08 | 1e-13 (on a bound) | - to - | - | - |
| cobalt_oxidised | 0 to 72.9 | 46.7 | 41 to 52.4 | - | - |
| oxidised | 1e-05 to 100 | 0.805 | 0.653 to 0.991 | - | - |

G_bio_two_pools_n05: objectives of the starts 259, 243, 252

| Parameter | Bounds | Value | 95 % interval, linearised | 95 % interval, profile: within | Bounded by the data (below, above) |
|---|---|---|---|---|---|
| gangue | 0.03 to 3 | 0.275 | 0.262 to 0.289 | - | - |
| acidity | 0.325 to 6.5 | 6.5 (on a bound) | - to - | - | - |
| sulfide | 0.001 to 1 | 0.001 (on a bound) | - to - | - | - |
| goethite | 1e-05 to 0.1 | 0.00738 | 0.00631 to 0.00863 | - | - |
| acid | 0.01 to 100 | 0.518 | 0.146 to 1.84 | - | - |
| ferric | 0.0001 to 1 | 0.0001 (on a bound) | - to - | - | - |
| sulfur_acid | 0 to 1 | 1 (on a bound) | - to - | - | - |
| biology | 1e-13 to 1e-08 | 1e-13 (on a bound) | - to - | - | - |
| cobalt_oxidised | 0 to 72.9 | 52.4 | 46.8 to 57.9 | - | - |
| oxidised | 1e-05 to 100 | 0.0878 | 0.0762 to 0.101 | - | - |

G_bio_two_pools_low: objectives of the starts 259, 248, 244

| Parameter | Bounds | Value | 95 % interval, linearised | 95 % interval, profile: within | Bounded by the data (below, above) |
|---|---|---|---|---|---|
| gangue | 0.03 to 3 | 0.293 | 0.275 to 0.313 | - | - |
| acidity | 0.325 to 6.5 | 5.64 | 1.68 to 6.5 | - | - |
| sulfide | 0.001 to 1 | 0.001 (on a bound) | - to - | - | - |
| goethite | 1e-05 to 0.1 | 0.00995 | 0.00824 to 0.012 | - | - |
| acid | 0.01 to 100 | 0.122 | 0.01 to 100 | - | - |
| ferric | 0.0001 to 1 | 0.0165 | 0.000151 to 1 | - | - |
| sulfur_acid | 0 to 1 | 1 (on a bound) | - to - | - | - |
| biology | 1e-13 to 1e-08 | 1e-13 (on a bound) | - to - | - | - |
| cobalt_oxidised | 0 to 81.3 | 47.7 | 41.9 to 53.6 | - | - |
| oxidised | 1e-05 to 100 | 0.763 | 0.62 to 0.938 | - | - |

G_bio_two_pools_high: objectives of the starts 263, 248, 244

| Parameter | Bounds | Value | 95 % interval, linearised | 95 % interval, profile: within | Bounded by the data (below, above) |
|---|---|---|---|---|---|
| gangue | 0.03 to 3 | 0.287 | 0.271 to 0.303 | - | - |
| acidity | 0.325 to 6.5 | 5.72 | 1.74 to 6.5 | - | - |
| sulfide | 0.001 to 1 | 0.001 (on a bound) | - to - | - | - |
| goethite | 1e-05 to 0.1 | 0.00882 | 0.00755 to 0.0103 | - | - |
| acid | 0.01 to 100 | 0.134 | 0.01 to 100 | - | - |
| ferric | 0.0001 to 1 | 0.0086 | 0.0001 to 0.86 | - | - |
| sulfur_acid | 0 to 1 | 1 (on a bound) | - to - | - | - |
| biology | 1e-13 to 1e-08 | 1e-13 (on a bound) | - to - | - | - |
| cobalt_oxidised | 0 to 65 | 45.6 | 40 to 51.2 | - | - |
| oxidised | 1e-05 to 100 | 0.857 | 0.692 to 1.06 | - | - |

G_bio_reconciled: objectives of the starts 245, 245, 245

| Parameter | Bounds | Value | 95 % interval, linearised | 95 % interval, profile: within | Bounded by the data (below, above) |
|---|---|---|---|---|---|
| gangue | 0.03 to 3 | 0.263 | 0.247 to 0.281 | - | - |
| acidity | 0.325 to 6.5 | 6.5 (on a bound) | - to - | - | - |
| sulfide | 0.001 to 1 | 0.0252 | 0.0184 to 0.0344 | - | - |
| goethite | 1e-05 to 0.1 | 0.00283 | 0.0024 to 0.00333 | - | - |
| acid | 0.01 to 100 | 43 | 31.8 to 58.2 | - | - |
| ferric | 0.0001 to 1 | 0.0001 (on a bound) | - to - | - | - |
| sulfur_acid | 0 to 1 | 0 (on a bound) | - to - | - | - |
| biology | 1e-13 to 1e-08 | 2.4e-11 | 2.12e-11 to 2.7e-11 | - | - |
| cobalt_altered | 0 to 35.5 | 17.3 | 13.5 to 21.2 | - | - |

G_bio_carriers_reconciled: objectives of the starts 239, 239, 250, 239, 241, 241, 239, 252, 241, 238, 241

| Parameter | Bounds | Value | 95 % interval, linearised | 95 % interval, profile: within | Bounded by the data (below, above) |
|---|---|---|---|---|---|
| gangue | 0.03 to 3 | 0.263 | 0.245 to 0.284 | - | - |
| acidity | 0.325 to 6.5 | 1.62 | 0.616 to 4.26 | - | - |
| sulfide | 0.001 to 1 | 0.0188 | 0.0122 to 0.0289 | - | - |
| goethite | 1e-05 to 0.1 | 0.00293 | 0.00244 to 0.00352 | - | - |
| acid | 0.01 to 100 | 7.97 | 4.62 to 13.7 | - | - |
| ferric | 0.0001 to 1 | 0.0001 (on a bound) | - to - | - | - |
| sulfur_acid | 0 to 1 | 0 (on a bound) | - to - | - | - |
| biology | 1e-13 to 1e-08 | 2.41e-11 | 1.99e-11 to 2.93e-11 | - | - |
| cobalt_altered | 0 to 35.5 | 21.4 | 6.21 to 35.5 | - | - |
| carriers | 0.5 to 44 | 9.64 | 3.83 to 15.4 | - | - |
| carrier_rate | 0.001 to 1e+03 | 228 | 33.3 to 1e+03 | - | - |
