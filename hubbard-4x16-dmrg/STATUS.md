# X-hubbard-4x16-open-dmrg checkpoint (2026-12-25 21:28 ET)

Claim: research-index 783991504. `Hubbard/rectangular-4x16_64_PO_32_2` excluded because open upstream PR #521 already adds it.

Energies are block2 SU(2) totals, not yet exported or scored by op_verify, because none is below the listed variational energy.

## Open `Hubbard/rectangular-4x16_64_O_28_8`
Listed variational -43.8636672 (DMRG, SU(2) bond 12000). Listed series: D=500 -42.8123, D=1000 -43.6739, D=2500 -43.8040, D=5000 -43.8439, D=8000 -43.8572, D=12000 -43.86366.

| order | D | E | discarded weight |
|---|---:|---:|---:|
| col | 50 | -39.23829323 | 4.41e-3 |
| col | 100 | -40.66939821 | 1.35e-3 |
| col | 200 | -41.72424468 | 8.51e-4 |
| col | 400 | -42.76821202 | 4.86e-4 |
| snake | 50 | -39.39463395 | 2.94e-3 |
| snake | 100 | -40.86589125 | 1.29e-3 |
| snake | 200 | -41.88423373 | 9.35e-4 |
| snake | 400 | -43.07517506 | 3.78e-4 |

Best so far: snake D=400, +0.788492 above listed. Continuation to D=600 and D=800 is running.

## Torus `Hubbard/rectangular-4x16_64_P_28_8`
Listed variational -49.05312 ± 0.000896 (VMC).

| order | D | E | discarded weight |
|---|---:|---:|---:|
| snake | 50 | -44.13759755 | 3.69e-3 |
| snake | 100 | -45.46211068 | 1.85e-3 |
| snake | 200 | -46.59566193 | 1.03e-3 |
| snake | 400 | -47.63647448 | 2.86e-4 |

Best so far: snake D=400, +1.416646 above listed. Continuation to D=600 is running.

Peak RSS so far: torus 771 MB, open snake 663 MB. Both under 1.3 GB.

Incident: a continuation of the open snake run was started on the same scratch folder while snake D=400 was still running. That D=400 was lost and the continuation later printed xsyev warnings. It was killed, and the snake run was resumed from the saved D=200 state, which produced the D=400 value above.
