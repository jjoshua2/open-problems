# States of the effort trial, prepared as entries

Best saved states of the timed runs (claim `X-effort-trial`) on three cells, with the verifier runs in `.github/workflows/effort-trial-verifier.yml`. Verifier 1.14.4 (commit d3af78f), CPU. A run that stops at its time limit does not qualify, so `budget.py` fixes the number of samples before the run starts. The first launch had no such budget and was cancelled.

| folder | cell | state |
|---|---|---|
| `hubbard-8x8-open` | Hubbard/square_64_O_28_8 | `state.npz`: sum of two trained states with one Hamiltonian step; `state_without_step.npz`: the same without the step |
| `hubbard-6x16-open` | Hubbard/rectangular-6x16_96_O_42_8 | `state.npz`: striped backflow determinant with one Hamiltonian step; `state_plain.npz`: without the step |
| `gas-36-rs5-a`, `-b`, `-c` | HEG3D/rect-3x3x2_36_P_18_18_5 | three trained states; `-b` is too slow for a 6-hour run and is not run |
| `gas-36-rs5-sum` | the same | sum of the three, slow in the verifier, not run |
| `j1j2-8x8-j06` | J1J2/square_64_P_0.6 | two projected pairing states with a neural factor over 1,024 lattice images and one Hamiltonian step; own sampling -0.484000(25) per site. The original file of the trial's best state. About 2 ms a configuration on 4 cores, so the verifier's burn-in alone (270 million configurations with the second sampler) would take days, and it is not run here |

`package.py` writes the entry folder from the two verifier cards of a state. It stops if a run did not qualify or if the energy is not 3 standard errors below the listed value.
