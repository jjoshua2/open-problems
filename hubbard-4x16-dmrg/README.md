# X-hubbard-4x16-open-dmrg

SU(2) block2 DMRG on the open and torus 4x16 Hubbard rows at Nf = 28, U = 8. Energies are block2 totals. No state was exported to qmbl-mps and `op_verify` was not run, because no state reached its listed variational energy.

`Hubbard/rectangular-4x16_64_PO_32_2` was not part of this line: open upstream PR #521 already adds it.

## Open `Hubbard/rectangular-4x16_64_O_28_8`

Listed variational -43.8636672, the Chan-group SU(2) DMRG at bond 12000.

| Order | D | Energy | Discarded weight |
|---|---:|---:|---:|
| column | 50 | -39.23829323 | 4.41e-3 |
| column | 100 | -40.66939821 | 1.35e-3 |
| column | 200 | -41.72424468 | 8.51e-4 |
| column | 400 | -42.76821202 | 4.86e-4 |
| snake | 50 | -39.39463395 | 2.94e-3 |
| snake | 100 | -40.86589125 | 1.29e-3 |
| snake | 200 | -41.88423373 | 9.35e-4 |
| snake | 400 | -43.07517506 | 3.78e-4 |
| snake | 600 | -43.48719954 | 3.38e-4 |

Best finished state: snake D=600, **-43.48719954**, which is **0.376468 above** listed. The D=800 continuation was stopped unfinished. Peak RSS of that process was 838 MB.

## Torus `Hubbard/rectangular-4x16_64_P_28_8`

Listed variational -49.05312 ± 0.000896 (VMC).

| Order | D | Energy | Discarded weight |
|---|---:|---:|---:|
| snake | 50 | -44.13759755 | 3.69e-3 |
| snake | 100 | -45.46211068 | 1.85e-3 |
| snake | 200 | -46.59566193 | 1.03e-3 |
| snake | 400 | -47.63647448 | 2.86e-4 |
| snake | 600 | -47.82308988 | 2.70e-4 |

Best finished state: snake D=600, **-47.82308988**, which is **1.230030 above** listed. The gain from D=400 to D=600 was only 0.1866, and the discarded weight barely fell.

## Ceiling

On this CPU budget the honest ceiling is the snake D=600 states above. Both stay above listed. The open listed value is already a bond-12000 DMRG, far above the roughly 1,200 multiplets the verifier contracts exactly on 64 sites, so an exactly contracted MPS is not a realistic route to that row.
