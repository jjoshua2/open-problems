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

A jump from 10 to 30 atoms without retraining works at 2.8 bohr (-0.53834(29) per atom, 24 samples per chain) and fails at 1.8 and 1.4. Growing the chain in steps fixes the short spacings.

## 30 atoms, hartree per atom

Fresh chains, 10,240 samples each, error from 256 independent chains (`measure.py`, `results/`). Listed is the best variational value; LR-DMC is Motta et al. (2017), projected.

| R (bohr) | Ours | Listed | Lower by | LR-DMC |
|---|---|---|---|---|
| 1.2 | -0.500849(172) | -0.500199 | 0.65 mHa | -0.501766 |
| 1.4 | -0.542388(129) | -0.541425 | 0.96 mHa | -0.542757 |
| 1.6 | -0.560204(119) | -0.559065 | 1.14 mHa | -0.560384 |
| 1.8 | -0.565261(98) | -0.564180 | 1.08 mHa | -0.565498 |
| 2.0 | -0.563658(109) | -0.562636 | 1.02 mHa | -0.564029 |
| 2.4 | -0.552419(71) | -0.550876 | 1.54 mHa | -0.552479 |
| 2.8 | -0.538172(57) | -0.536326 | 1.85 mHa | -0.538208 |
| 3.2 | -0.525559(56) | -0.523410 | 2.15 mHa | -0.525553 |
| 3.6 | -0.515824(59) | -0.513577 | 2.25 mHa | -0.516011 |

`verify.py` runs the official verifier's own sampler, local energy and gates with a chain count that fits a small CPU.
