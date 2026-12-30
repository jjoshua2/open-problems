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

`states/h30A_v2.npz` and `h30B_v2.npz` are the same two states with three constants subtracted inside log|psi| (psi times a constant), which lowers floating-point noise.

`states/cells/` holds one file per instance (`pack_cell.py`); entries use these. The verifier checks the kinetic energy by finite differences with step 1e-4, which multiply a rounding error of 2e-14 in log|psi| by 1e10. Two changes keep that error well inside the gate, with the same function up to a constant and rounding (`logpsi_dev` in `state.py`):

1. Every number that depends on the parameters and atoms alone is stored. Recomputed inside each compiled function, its last digits differ between two compilations, which shifted all samples alike by up to 2.5e-4 hartree.
2. Hidden units are carried as deviations from stored references. Per-sample noise at 2.8 bohr fell from 2.4e-4 to 3.4e-5 hartree, and the mean gap is 1e-7 +/- 2e-6 against a full-budget limit of 2.7e-5 (`gap3.py`).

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

## 50 atoms, with no training at that length

`h30B_v1` (1.4 to 2.0 bohr) and `h30A_v1` (2.4 to 3.6) run unchanged on 50-atom chains (`measure.py --n 50`, 4,096 samples each, 128 independent chains, burn-in 4,000 moves with exchanges, `results/n50_transfer.json`):

| R (bohr) | Ours | Listed | Lower by | LR-DMC |
|---|---|---|---|---|
| 1.4 | -0.541139(183) | -0.539960 | 1.18 mHa | -0.541526 |
| 1.6 | -0.559848(151) | -0.558356 | 1.49 mHa | -0.559922 |
| 1.8 | -0.565177(138) | -0.563812 | 1.37 mHa | -0.565430 |
| 2.0 | -0.563420(219) | -0.562419 | 1.00 mHa | -0.564093 |
| 2.4 | -0.552478(104) | -0.550492 | 1.99 mHa | -0.552615 |
| 2.8 | -0.538133(96) | -0.535627 | 2.51 mHa | -0.538339 |
| 3.2 | -0.525560(93) | -0.522209 | 3.35 mHa | |
| 3.6 | -0.515830(104) | -0.511923 | 3.91 mHa | -0.516164 |

Entry files for all eight are in `states/cells/chain_50_R*.npz` (`samp50.py`, `pack_cell.py`). They agree with the separate code in `lap.py` to 3e-13 and pass the verifier's kinetic_paths check with the full-budget error bar (`gate.py`, `results/n50_kinetic_gate.txt`: gaps 2e-6 to 1.4e-5 hartree, limits 4e-5 to 9e-5). The other gates have not been run at 50 atoms.

These can't be entered yet. The sampler report is [verifier issue 7](https://github.com/quantum-many-body-leaderboard/verifier/issues/7). The verifier's README says correct states from 50 atoms up fail its R-hat gate. With 64 chains at 2.8 bohr we get 1.07 and 1.11 at its 50 moves per sample, and 1.020 with 200 moves per sample at the same 256 samples (`mix.py CKPT 50 2.8 64 1024`).

## 1.0 bohr: a second band

Electrons farther than 4 bohr from the axis, per chain (`outer_count.py`, 256 chains):

| R (bohr) | 1.0 | 1.2 | 1.4 | 1.6 | 2.0 | 2.8 |
|---|---|---|---|---|---|---|
| 10 atoms | 0.135(10) | 0.031(4) | 0.018(3) | 0.020(4) | 0.033(5) | 0.062(6) |
| 30 atoms | 1.72(5) | 0.121(13) | 0.036(5) | | | |

At 1.0 bohr about two electrons of the 30-atom chain have left the inner band; the 10-atom chain has too few levels for that. Hartree-Fock agrees (`bands.py`): 14 pairs in the inner band and the 15th in an orbital 5.4 bohr wide. Electrons moving to an outer band at short bonds is known physics (Motta et al. 2020), not a finding of ours. The 30-atom state at 1.0 bohr behind this count is not a good one: about -0.418 per atom, against -0.421573 listed.

It is also why training fails there. What we tried, all from the 400-step state: a start with 14 + 1 pairs per spin in two bands, long single-electron moves (`swap.outer`, exact averages in `test_outer.py`), 640 samples per step, 100 times the damping, steps scaled per array (`train.py --leaf`), 200 moves between steps. In every run the scatter of the local energy grew from 0.6 to above 1 hartree and the energy stopped near -0.419. An apparent -0.426 in the first two-band run came from samples that lagged behind the changing state; do not quote it. `step_check.py` compares one step with its prediction on unseen samples: per-array scaling with damping 1e-2 was the only setting that gained there (0.5 to 0.8 mHa per atom in one step), but it did not hold up over many steps.

## Two checks that found nothing

- Total spin (`spin.py`): <S^2> = 0.019(15), 0.023(14), -0.013(18), 0.024(28) at 1.2, 2.0, 2.8, 3.6 bohr for 30 atoms.
- Long spin or charge waves (`waves.py`): a factor in |S_q|^2 or |N_q|^2 for the four longest waves would gain at most 0.02 mHa per atom at 2.8 and 3.6 bohr, to second order.

## Will the official sampler converge?

The verifier moves all electrons at once with Gaussian steps, 50 moves between records, 256 records per chain. `mix.py` repeats that schedule. Largest R-hat, 64 chains, one seed (above 1.05 the entry fails, between 1.01 and 1.05 it warns):

| R | 1.2 | 1.4 | 1.6 | 1.8 | 2.0 | 2.4 | 2.8 | 3.2 | 3.6 |
|---|---|---|---|---|---|---|---|---|---|
| R-hat | 1.084 | 1.048 | 1.038 | 1.042 | 1.043 | 1.040 | 1.043 | 1.052 | 1.064 |

At long bonds the spin pattern turns over slowly, because an up and a down electron have to squeeze past each other. Our own sampler (`swap.py`) adds exchanges of an up and a down electron; `test_swap.py` checks it against exactly known averages.

## A rule from 2 and 4 atoms

From 2.0 bohr up the chain is N spins. With E_S and E_T the singlet and triplet energies of H2 at the same bond length (full CI, aug-cc-pVTZ):

    E_N = -N/2 + (N-1) V + J e(N) + (N-2) m,   V = (E_S + 3 E_T)/4 + 1,   J = E_T - E_S

e(N) is the ground energy of the open spin-1/2 Heisenberg chain, and m is what H4 misses per triple of neighbours (`small.py`, full CI in cc-pVDZ against H2 in the same basis). Nothing comes from a chain longer than 4 atoms. Rule minus published LR-DMC, mHa per atom (`rule_all.py`):

| R (bohr) | 1.0 | 1.2 | 1.4 | 1.6 | 1.8 | 2.0 | 2.4 | 2.8 | 3.2 | 3.6 |
|---|---|---|---|---|---|---|---|---|---|---|
| 10 atoms | -7.29 | -4.81 | -2.36 | -1.01 | -0.38 | -0.15 | -0.08 | -0.09 | -0.08 | -0.09 |
| 30 atoms | -7.49 | -8.35 | -3.56 | -1.18 | -0.22 | +0.12 | +0.07 | -0.06 | -0.13 | -0.09 |
| 50 atoms | -7.27 | -9.23 | -3.89 | -1.22 | -0.15 | +0.16 | +0.05 | -0.09 | -0.11 | -0.03 |

**Correction.** The table above uses H2 in aug-cc-pVTZ and the H4 miss m in cc-pVDZ, and part of its agreement comes from basis errors that cancel. With better inputs (H2 at the basis-set limit, which reproduces the exact H2 energy to 0.005 mHa; m in cc-pVTZ, then carried to the limit by X^-3), rule minus LR-DMC in mHa per atom for 10 / 30 / 50 atoms:

| R (bohr) | 1.6 | 2.0 | 2.4 | 2.8 | 3.2 | 3.6 |
|---|---|---|---|---|---|---|
| m in cc-pVTZ | -1.23 / -1.30 / -1.32 | -0.20 / +0.17 / +0.23 | -0.10 / +0.15 / +0.15 | -0.17 / -0.06 / -0.08 | -0.20 / -0.20 / -0.17 | -0.20 / -0.17 / -0.10 |
| m at the limit | -0.79 / -0.79 / -0.80 | +0.22 / +0.66 / +0.73 | +0.28 / +0.60 / +0.61 | +0.14 / +0.31 / +0.30 | +0.04 / +0.08 / +0.11 | -0.01 / +0.06 / +0.13 |

So the rule holds to about 0.13 mHa per atom from 3.2 bohr up and to 0.2 to 0.7 mHa between 2.0 and 2.8. The step of m from cc-pVTZ to the limit (0.25 to 0.5 mHa) is an estimate from two basis sets. The error grows as bonds shorten, so the apparent sharp end of the rule near 1.8 bohr, and its link to the spin and metal-insulator changes, should not be relied on.
(`small_sym.py`, `h2conv.py`, `rule_cbs.py`.)

Long-bond chains as Heisenberg spins are known physics; two web searches did not find this parameter-free rule, which is not proof that it is new.
