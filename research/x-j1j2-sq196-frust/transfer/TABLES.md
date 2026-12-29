# All transfer screens

Each point uses seed 121 and all 4,096 draws. Errors are the maximum of chain, blocking and autocorrelation estimates. These screens selected candidates only.

| Model | Checkpoint | Listed¹ | Indexed | Screen | Hill √n / 1% |
|---|---|---:|---:|---:|---:|
| Heisenberg/pyrochlore-2x2x4_64_P | pyrochlore-2x2x4_64 | -0.492400 | -0.49652747 | -0.49752739 ± 0.00011238 | 3.16 / 2.86 |
| Heisenberg/pyrochlore-2x2x6_96_P | pyrochlore-2x2x6_96 | -0.491700 | -0.49718378 | -0.49700866 ± 0.00013330 | 2.41 / 2.75 |
| Heisenberg/pyrochlore-2x4x6_192_P | pyrochlore-2x4x6_192 | -0.491500 | -0.49665709 | -0.49652591 ± 0.00009339 | 2.55 / 1.98 |
| Heisenberg/pyrochlore-3x3x3_108_P | pyrochlore-3x3x3_108 | -0.487100 | -0.49098467 | -0.49090178 ± 0.00014259 | 1.90 / 1.70 |
| Heisenberg/shuriken_96_P | shuriken_96 | -0.438260 | -0.43998185 | -0.44012077 ± 0.00006509 | 2.34 / 3.04 |
| J1J2/square_100_P_0.44 | 100-refit_044_pbc | -0.512730 | -0.512679 | -0.51276941 ± 0.00003465 | 2.78 / 2.90 |
| J1J2/square_100_P_0.46 | 100-refit_046_pbc | -0.507440 | -0.507414 | -0.50731146 ± 0.00004010 | 2.86 / 3.74 |
| J1J2/square_100_P_0.48 | 100-refit_048_pbc | -0.502310 | -0.502301 | -0.50227797 ± 0.00004554 | 2.71 / 2.59 |
| J1J2/square_100_P_0.6 | 100-refit_06_pbc | -0.478390 | -0.478424 | -0.47821391 ± 0.00008100 | 2.77 / 3.11 |
| J1J2/square_144_P_0.44 | 144-two_0.44_bc1-1 | -0.512250 | -0.512084 | -0.51199012 ± 0.00003820 | 2.78 / 3.16 |
| J1J2/square_144_P_0.46 | 144-two_0.46_bc1-1 | -0.506970 | -0.506642 | -0.50661106 ± 0.00003848 | 2.47 / 2.17 |
| J1J2/square_144_P_0.6 | 144-new06 | -0.477150 | — | -0.47678067 ± 0.00006811 | 2.48 / 2.79 |
| J1J2/square_196_P_0.44 | 196-two_0.44_bc11 | -0.512000 | -0.511981 | -0.51194701 ± 0.00002843 | 2.98 / 3.53 |
| J1J2/square_196_P_0.46 | 196-two_0.46_bc11 | -0.506750 | -0.506674 | -0.50664241 ± 0.00003105 | 2.29 / 2.44 |
| J1J2/square_196_P_0.48 | 196-two_0.48_bc11 | -0.501590 | -0.50157 | -0.50154495 ± 0.00002950 | 2.44 / 2.70 |
| J1J2/square_196_P_0.6 | 196-refit_0.6_bc11 | -0.476780 | -0.4770064 | -0.47716764 ± 0.00007491 | 1.87 / 2.02 |

¹ Listed values use the December 28 research-index progress snapshot. For J1J2/square_144_P_0.6 the verifier instance selects −0.4784. The pilot misses both targets.

## New independent seeds

| Cell | Energy/site | SE below prior² | Pooled Hill by seed | Lowest start fit | Failed checks |
|---|---:|---:|---:|---:|---|
| J1J2/square_100_P_0.44 | -0.51271426 ± 0.00001344 | 1.41 | 2.57 / 2.41, 2.01 / 2.14 | 1.88 | listed margin |
| Heisenberg/pyrochlore-2x2x4_64_P | -0.49790596 ± 0.00004919 | 22.44 | 2.74 / 2.41, 2.86 / 2.70 | 2.39 | None |
| Heisenberg/pyrochlore-2x2x6_96_P | -0.49724544 ± 0.00004734 | 1.12 | 1.97 / 1.89, 1.82 / 1.87 | 1.61 | pooled tail |
| Heisenberg/shuriken_96_P | -0.44009187 ± 0.00002996 | 3.23 | 2.30 / 2.21, 2.23 / 2.12 | 1.93 | None |

² Signed difference divided by quadrature SE using published sampling errors. This comparison cannot account for the systematic uncertainty of the older short warm-ups. The prespecified record rule also requires >3 combined SE against the prior. Start-group Hill fits were reported separately.
