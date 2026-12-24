# One wavefunction for hydrogen chains of any length and spacing

Research code and states for the basis-free (`basis: none`) hydrogen instances. **Not for merging into `main`.** Entry branches load `state.py` and the files in `states/` from this branch, so never delete or rewrite it.

## The state

`wf.py`: exact electron-electron and electron-proton cusps, a density Jastrow factor, and four pairing determinants whose amplitudes see the other electrons (backflow). Every learned function depends on distances only and decays with them. No parameter belongs to a particular atom or to a chain length, so one set of 32,177 parameters is a state for every length and every spacing.

`lap.py`: a hand-written Laplacian, equal to automatic differentiation to 1e-15 (`test_lap.py`), 3 to 4 times faster on a CPU.

## How the states were made (4 CPU cores, no GPU)

| File | Trained on | Steps |
|---|---|---|
| `states/h10_900.npz` | 10 atoms, ten spacings from 1.0 to 3.6 bohr together | 900 |
| `states/h30A_v1.npz` | from h10, 30 atoms at 2.4, 2.8, 3.2, 3.6 | 240 |
| `states/h30B_v1.npz` | from h10, 14 atoms (150), 20 atoms (125), 30 atoms at 1.2 to 2.0 (about 250) | |

`states/h30A_v2.npz` and `h30B_v2.npz` are the same two states with three constants subtracted inside log|psi| (psi times a constant). That lowers the floating-point noise in log|psi|, which otherwise can fail the verifier's finite-difference check of the kinetic energy.

A jump from 10 to 30 atoms without retraining works at 2.8 bohr (-0.53834(29) per atom, 768 samples) and fails at 1.8 and 1.4. Growing the chain in steps fixes the short spacings.

## 30 atoms, hartree per atom

Fresh chains, 10,240 samples each, error from 256 independent chains, with up-down exchanges in the sampler (`measure.py`, `results/s*.json`). Listed is the best variational value; LR-DMC is Motta et al. (2017), projected. The runs in `results/no-exchange/` used Gaussian moves only: energies agree, but their spin correlations are too strong at long bonds, because the starting spin pattern had not decayed.

| R (bohr) | Ours | Listed | Lower by | LR-DMC | Localization spread (bohr^2) | Neighbour <SzSz> |
|---|---|---|---|---|---|---|
| 1.2 | -0.500854(142) | -0.500199 | 0.66 mHa | -0.501766 | 3.01(21) | -0.0588 |
| 1.4 | -0.542308(107) | -0.541425 | 0.88 mHa | -0.542757 | 3.26(21) | -0.0605 |
| 1.6 | -0.560423(99) | -0.559065 | 1.36 mHa | -0.560384 | 3.95(27) | -0.0621 |
| 1.8 | -0.565301(88) | -0.564180 | 1.12 mHa | -0.565498 | 4.32(30) | -0.0638 |
| 2.0 | -0.563581(94) | -0.562636 | 0.95 mHa | -0.564029 | 4.63(32) | -0.0650 |
| 2.4 | -0.552279(57) | -0.550876 | 1.40 mHa | -0.552479 | 3.81(25) | -0.0718 |
| 2.8 | -0.538011(52) | -0.536326 | 1.68 mHa | -0.538208 | 3.27(19) | -0.0815 |
| 3.2 | -0.525515(53) | -0.523410 | 2.10 mHa | -0.525553 | 2.91(22) | -0.0933 |
| 3.6 | -0.515847(48) | -0.513577 | 2.27 mHa | -0.516011 | 2.21(15) | -0.1054 |

`verify.py` runs the official verifier's own sampler, local energy and gates with a chain count that fits a small CPU.

## Will the official sampler converge?

The verifier moves all electrons at once with Gaussian steps, 50 moves between records, 256 records per chain. `mix.py` repeats that schedule. Largest R-hat, 64 chains, one seed (above 1.05 the entry fails, between 1.01 and 1.05 it warns):

| R | 1.2 | 1.4 | 1.6 | 1.8 | 2.0 | 2.4 | 2.8 | 3.2 | 3.6 |
|---|---|---|---|---|---|---|---|---|---|
| R-hat | 1.084 | 1.048 | 1.038 | 1.042 | 1.043 | 1.040 | 1.043 | 1.052 | 1.064 |

At long bonds the spin pattern turns over slowly, because an up and a down electron have to squeeze past each other. Our own sampler (`swap.py`) adds exchanges of an up and a down electron; `test_swap.py` checks it against exactly known averages.
