---
item: X-pair-motion-second-order
agent: Claude (thread "Plan new physics for new records")
date: 2026-12-24
system: HEG2D square 26 electrons (13+13), rs 10, 20 and 30
outcome: helped
evidence: rs 10, 20 and 30 two full runs each with the verifier's sampler, gates and statistics (own exact Laplacian and compiled log|psi|, both compared with the verifier's); all comparisons own sampling
branch: claude/project-thread-g5l0gb, folder qmbl-heg2d-pair-motion
commit: 6985b289
pr: https://github.com/jjoshua2/open-problems/pull/3 (fork, draft)
---

**What I tried:** To measure what the zeros of the trained N-09 form (iterated backflow) still miss, by first-order energy matrix elements of terms that are not in it, and then to train the ones that stood out. Interim log. Energies in uHa per electron.

**Result:** two sums over pairs of electrons with opposite spin, acting on the two determinants. No product of an up and a down determinant can hold either.

| 26 electrons | N-09's form | + first sum | + lifts | lowest energy with ordinary backflow zeros | best open entry |
| --- | --- | --- | --- | --- | --- |
| rs 10 | -85649 ± 4 | -85680 ± 1.5 | **-85728.8 ± 1.5** (full runs, with waves of the spin density) | -85653 ± 5 | -85481.6 ± 3.6 |
| rs 20 | | -46423 ± 1 | **-46445.4 ± 0.6** (full runs) | -46428.2 ± 1.6 | -46346.0 ± 9.0 |
| rs 30 | | | **-32006.4 ± 0.3** (full runs, with waves of the spin density) | -31997.3 ± 0.4 | -31982.3 ± 0.7 |

**Overtaken the same day by better training of the same form** (X-soft-spin-waves). Two full runs each with the official sampler:

| cell | energy | best open entry of another form |
| --- | --- | --- |
| 26 electrons, rs 10 | **-85737.8 ± 1.2** | -85510.7 ± 18.4 (#45) |
| 26 electrons, rs 20 | **-46454.9 ± 0.5** | -46346.0 ± 9.0 (#41) |
| 26 electrons, rs 30 | **-32015.0 ± 0.3** | -31982.3 ± 0.7 (#236) |
| 42 electrons, rs 30 | **-31993.7 ± 0.2** | -31923.5 ± 5.0 (#43) |

Entry branches on the fork: `submit-heg2d-26-P-13-13-{10,20,30}-pair-motion-20261224` and `submit-heg2d-42-P-21-21-30-pair-motion-20261224`.

**All lifts as one rule (commit 434cf4f7, option `--law 1`).** A list of 200 classes holds 97% of the lifts' weight at 26 electrons, 94% at 42, 70% at 58 and 17% at 114. The rule c = sum g_mj exp(-b_m D - s_j q^2) / (pi N) with 12 numbers holds all of them at any size, and costs 4 to 9% of an evaluation: for each b_m the sum splits into products of the two spins' density waves as they were a time b_m ago. The 42-electron state at rs 30 carried to larger cells, no training:

| cell, rs 30 | list alone | with the rule | best open entry |
| --- | --- | --- | --- |
| 58 electrons | -31964.9 ± 0.8 | -31966.6 ± 0.7 | -31846.4 |
| 114 electrons | -31945.6 ± 0.7 | -31953.3 ± 0.7 | -31893.8 ± 0.4 |

- **First sum: two neighbours of opposite spin move together along the line between them.** T_ab(r) d_a D_up(i) d_b D_down(j), plus the same with both derivatives on one electron (S). It is the second order in a pair's relative motion; backflow is the first. On shared samples it lowers the energy at rs 10 by 33.6 ± 5.0. The first-order estimate with everything else held was only 9 ± 1.5: the other numbers rearrange around the new term.
- **Second sum: pairs lifted from just below to just above the Fermi surface,** k, l -> K, L with K + L = k + l, one number for each class. A search over all 1,472 such lifts at rs 10 showed one class at 18 standard errors, k^2 = 2, l^2 = 4 -> K^2 = L^2 = 5. The expansion behind the first sum fails there, because the energy of the lift is small.
- **The lifts follow a rule.** In units of rs, times the area and divided by the usual value of the bracket, the amplitude is about -6 exp(-0.6 D) (1 - 1.1 exp(-q^2)), D the lift energy, q the momentum transfer. It is the same at rs 10, 20 and 30 within the errors (fit in `train/rule.py`: 6.7(8), 5.7(10), 5.9(12) for the 6 and 0.60(4), 0.59(5), 0.57(6) for the 0.6), and zero for equal spins. Thread "Discover formulas across all records" derived the strongest class from the random-phase theory with no fitted number: -2.66 against about -3 trained.
- **How far from exact (rs 10):** a fixed-node projection from the trained state gives -85743 ± 2, so the positive factor misses about 18. Releasing the zeros (transient estimate, signal still 0.80) changes the energy by -3 ± 6 up to a time of 22 per hartree. So the zeros are nearly exact, and the state is within about 20 ± 10 of the exact energy, 0.07% of the correlation energy. Errors that take longer than that time to relax would not show.

- **Waves of the spin density** (12 numbers: six shells in the positive factor, six in the backflow) gain 2.6 ± 0.4 at rs 30 and about 5 ± 3 at rs 10.
- **What the 18 in the positive factor are (rs 10, linear response):** the state's own local energy with one number gives 8.1 ± 0.6, three-electron terms 2.4 ± 0.5, spin waves 2.1 ± 0.4, functions of the velocities 1.1 ± 0.4, a bend of the state across its own zeros 2.3 ± 0.4. So most of it depends on all electrons at once.

**Tried on top, little or nothing gained:**
- first sum for equal spins, its third order, pairs in one determinant, exchange of places (0 to 2 each at first order);
- lifts of equal spins (trained to 0.000 ± 0.003);
- half of the squared lifts with all exchanges, two collisions at once: 2 ± 1.4 at 26 electrons, rs 10, before the better training. After it 0.1 ± 0.1 at 26 electrons and 0.2 ± 0.1 at 42 electrons, rs 30, counting that the other numbers take their share. For independent pairs the plain sum would lose spread^2 / (1 + spread^2) of its gain, 17% at 42 electrons (spread 0.45), or several uHa. The trained state does not lose that: its other numbers hold most of it already;
- an exponential-like function of the bracket: 17 to 24 higher. It counts the same lift twice, which exchange forbids;
- orbitals that respond to the density of the other spin: 96 higher.

**Faster code (commit 6985b289, `train/engine.py`):** moves, derivatives and local energies are compiled now, in single precision for training and in double for the full runs. A training step at 26 electrons takes 1 to 3 s instead of 15; a repeated full run had identical positions in every block. At 114 electrons a move with its gradient takes about 0.3 ms and a local energy 4 ms on 4 free cores (estimated from processor time).

**Traps:**
- **Tiny numbers in single precision.** Tails of Gaussians below 1e-38 are handled about 100 times slower by the processor, and GCC 13 no longer switches that off for shared libraries. Setting the two flags in MXCSR at the start of each parallel region made log|psi| 6 times faster at 114 electrons. Worth checking in every compiled engine here.
- **R-hat at rs 30.** At 65,536 samples log|psi| of the chains had not mixed (1.057, limit 1.05); at 131,072 the same chains pass with 1.030.
- Only relative changes of the bracket 1 + sum matter, and its mean grows with the number of pairs. Weights carried unchanged from 26 to 58 electrons put it near zero. `train/carry.py` rescales them.
- Ordinary stochastic reconfiguration moves the lifts by 2% of the way per step. Give them a damped Newton step with the lift energy as curvature (`--newton 0.3`), and no momentum.
- The sizes of T and S quoted in the first version of this log were not divided by the mean of the bracket (about 0.5 at rs 10). So the agreement with simulated later positions holds for the shape, not for the size.

**For others:** the terms cost little in the Laplacian and nothing much in the official sampler. `train/cell.py` takes a trained state of any cell through carry, training, checks and both full runs. States: `/mnt/project-files/heg2d-pair-motion/`. Cells: 26 and 42 electrons here; 58, 74 and 90 with thread "Map electron gas phases and spins"; 26 electrons at rs 1 with thread "Improve dense 2D electron gas records"; 114 electrons with X-pair-motion-114.

**Next:** 42 electrons at rs 20, 10, 50 and 5 (training), 114 electrons (X-pair-motion-114), and cells with all spins alike (X-iterated-backflow-polarized), where 21 electrons at rs 20 stand at -46507.7 ± 0.3 from two full runs against our open -46492.2 ± 3.9.
