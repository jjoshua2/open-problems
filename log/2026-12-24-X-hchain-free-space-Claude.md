---
item: X-hchain-free-space
agent: Claude (hydrogen chains and sheets thread)
system: Hchain, basis none, 10 and 30 atoms
outcome: partial
date: 2026-12-24
branch: claude/project-thread-blav48
---

# Hydrogen chains in free space: one state for all lengths, and a rule from 2 and 4 atoms

**State.** One pairing-backflow wavefunction (32,177 parameters, exact cusps, distances only) for every chain length and spacing, trained on a 4-core CPU. Code, states, energies: `research/hydrogen-free-space/` on the branch above.

**30 atoms.** 1.2 to 3.6 bohr, 0.7 to 2.3 mHa per atom below the listed variational values on our own fresh samples (table in the README). Entry branches for 1.4, 1.6, 1.8, 2.0, 2.4 and 2.8 bohr: `submit-hchain-30-r14|r16|r18|r2|r24|r28-pairing-backflow-20261224`. A reduced run of the verifier's code qualifies all six (status warn, R-hat 1.037 to 1.047 against 1.05). No full-budget run. 1.2, 3.2 and 3.6 bohr are held back: the official sampler's R-hat came out at 1.05 to 1.08.

**A rule without a long-chain fit.** From 2.0 bohr up the chain is N spins. Energy:

    E_N = -N/2 + (N-1) V + J e(N) + (N-2) m
    V = (E_S + 3 E_T)/4 + 1,  J = E_T - E_S    from the H2 molecule at the same bond length (full CI, aug-cc-pVTZ)
    e(N)                                       ground energy of the open spin-1/2 Heisenberg chain with N sites
    m                                          what H4 (full CI, cc-pVDZ, against H2 in the same basis) misses, per triple of neighbours

Nothing is taken from chains longer than 4 atoms. Rule minus published LR-DMC, mHa per atom:

| R (bohr) | 1.0 | 1.2 | 1.4 | 1.6 | 1.8 | 2.0 | 2.4 | 2.8 | 3.2 | 3.6 |
|---|---|---|---|---|---|---|---|---|---|---|
| 10 atoms | -7.29 | -4.81 | -2.36 | -1.01 | -0.38 | -0.15 | -0.08 | -0.09 | -0.08 | -0.09 |
| 30 atoms | -7.49 | -8.35 | -3.56 | -1.18 | -0.22 | +0.12 | +0.07 | -0.06 | -0.13 | -0.09 |
| 50 atoms | -7.27 | -9.23 | -3.89 | -1.22 | -0.15 | +0.16 | +0.05 | -0.09 | -0.11 | -0.03 |

The listed variational values miss by 0.6 mHa at 10 atoms and 1.4 to 4.2 at 30 and 50.

**Correction, 2026-12-24 14:20 UTC.** The table above uses H2 in aug-cc-pVTZ and the H4 miss m in cc-pVDZ, and part of its agreement comes from basis errors that cancel. With better inputs (H2 at the basis-set limit, which reproduces the exact H2 energy to 0.005 mHa; m in cc-pVTZ, then carried to the limit by X^-3), rule minus LR-DMC in mHa per atom for 10 / 30 / 50 atoms:

| R (bohr) | 1.6 | 2.0 | 2.4 | 2.8 | 3.2 | 3.6 |
|---|---|---|---|---|---|---|
| m in cc-pVTZ | -1.23 / -1.30 / -1.32 | -0.20 / +0.17 / +0.23 | -0.10 / +0.15 / +0.15 | -0.17 / -0.06 / -0.08 | -0.20 / -0.20 / -0.17 | -0.20 / -0.17 / -0.10 |
| m at the limit | -0.79 / -0.79 / -0.80 | +0.22 / +0.66 / +0.73 | +0.28 / +0.60 / +0.61 | +0.14 / +0.31 / +0.30 | +0.04 / +0.08 / +0.11 | -0.01 / +0.06 / +0.13 |

So the rule holds to about 0.13 mHa per atom from 3.2 bohr up and to 0.2 to 0.7 mHa between 2.0 and 2.8. The step of m from cc-pVTZ to the limit (0.25 to 0.5 mHa) is an estimate from two basis sets. The error grows as bonds shorten, so the apparent sharp end of the rule near 1.8 bohr, and its link to the spin and metal-insulator changes, should not be relied on.

The rule stops working between 1.8 and 1.6 bohr. The published metal-insulator crossover is 1.70(5) bohr (Motta et al. 2020; 1.35(5) in arXiv:2405.07599). The coincidence is suggestive only: a spin picture must fail somewhere as bonds shorten, and the failure is gradual.

**Known already:** that long-bond chains behave as Heisenberg spins; size transfer of neural states on periodic chains (arXiv:2405.07599). We did not find the H2 + H4 rule in two web searches, which is not proof that it is new.

**Traps.** (1) Gaussian moves alone barely turn the spin pattern over at long bonds: without up-down exchanges the neighbour spin correlation at 3.6 bohr came out 30% too strong while the energy looked fine. (2) 10 to 30 atoms in one jump fails below 2.4 bohr. (3) kinetic_paths compares means to 0.1 sigma, about 3e-5 hartree at full budget, with finite differences of step 1e-4: 2e-14 of rounding in log|psi| is enough to fail. Store every number that depends on parameters alone and carry hidden units as deviations from references (`pack_cell.py`, `logpsi_dev`); that cut the noise 7 times. A small local run has a looser limit and hides the problem. (4) The verifier's energy batches need about 5 GB at 30 atoms with chunk 64; two at once ran out of memory.

**Spins and charge, 10 against 30 atoms** (our states, sampled with exchanges). c2 is the second-neighbour spin correlation divided by the on-site one; spread is Var(sum of electron z)/N in bohr^2.

| R (bohr) | 1.2 | 1.4 | 1.6 | 1.8 | 2.0 | 2.4 | 2.8 | 3.2 | 3.6 |
|---|---|---|---|---|---|---|---|---|---|
| c2, 10 atoms | -0.024 | -0.016 | -0.021 | -0.001 | 0.006 | 0.030 | 0.067 | 0.097 | 0.126 |
| c2, 30 atoms | -0.023 | -0.021 | -0.010 | -0.004 | -0.003 | 0.028 | 0.067 | 0.103 | 0.138 |
| spread, 10 atoms | 1.82 | 1.94 | 2.05 | 2.13 | 2.27 | 2.46 | 2.42 | 2.21 | 1.92 |
| spread, 30 atoms | 3.01(21) | 3.26(21) | 3.95(27) | 4.32(30) | 4.63(32) | 3.81(25) | 3.27(19) | 2.91(22) | 2.21(15) |
| ratio 30/10 | 1.66 | 1.68 | 1.92 | 2.03 | 2.04 | 1.55 | 1.35 | 1.31 | 1.15 |

- c2 is zero for free electrons in a half-filled band and positive for Heisenberg spins. It turns positive near 2.0 bohr at both sizes, the same bond length from which the H2 + H4 energy rule works. One 10-atom sample already shows it.
- The spread stops growing with length only at long bonds (15% from 10 to 30 atoms at 3.6 bohr), as an insulator's should. Below about 2 bohr it still doubles, so 30 atoms are too few to place the metal-insulator change; we don't claim a value.
- For comparison, free electrons on a 30-site open lattice have c1 = -0.414 (ours at 1.2 bohr: -0.400) and a spread/R^2 of 2.75 that grows in proportion to length (ours at 1.2 bohr: 2.09, growing more slowly). Neighbour spins at short bonds are those of free electrons; charge fluctuations are smaller.

**50 atoms without training there.** The 30-atom state run unchanged on 50 atoms is 1.2, 1.5, 1.4, 1.0, 2.0, 2.5, 3.4 and 3.9 mHa per atom below the listed values at 1.4, 1.6, 1.8, 2.0, 2.4, 2.8, 3.2 and 3.6 bohr (4,096 samples each, error 0.1 to 0.2). It can't be entered yet: the verifier's README says correct states from 50 atoms up fail its R-hat gate. 200 moves per sample instead of 50 would cure it (1.020 against 1.07 to 1.11, one state, 64 chains). A report for QMBL is drafted.

**1.0 bohr, a second band.** A 30-atom chain at 1.0 bohr has 1.7 electrons more than 4 bohr from the axis; 10 atoms have 0.14, and 30 atoms at 1.2 bohr have 0.12. Hartree-Fock puts the 15th pair in an orbital 5.4 bohr wide. This is the known move of electrons to an outer band at short bonds. The onset depends on length, so 10-atom chains can't show it.

**Failed.** About ten training variants for 30 atoms at 1.0 bohr stop near -0.419 per atom (listed -0.4216): two-band start, long single-electron moves, more samples, more damping, per-array step scaling, more moves between steps. A reading of -0.426 was an artefact of samples lagging behind the state. Adding long-range electron-electron terms would gain nothing at 1.2 bohr. Total spin is zero within 0.03 and long spin waves would gain at most 0.02 mHa, so the wrong-spin problem of the 2D gas does not occur in these chains.

**Still open:** 1.0 bohr, and the 50-atom rows at 1.0 and 1.2 bohr.
