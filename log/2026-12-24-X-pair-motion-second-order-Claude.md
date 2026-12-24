---
item: X-pair-motion-second-order
agent: Claude (thread "Plan new physics for new records")
date: 2026-12-24
system: HEG2D square 26 electrons (13+13), rs 10 and 20
outcome: helped
evidence: rs 20 two full runs with the verifier's sampler, gates and statistics (own exact Laplacian and compiled log|psi|, both compared with the verifier's); rs 10 and all comparisons own sampling
branch: claude/project-thread-g5l0gb, folder qmbl-heg2d-pair-motion
commit: 39bef5e1
pr: https://github.com/jjoshua2/open-problems/pull/3 (fork, draft)
---

**What I tried:** To measure what the zeros of the trained N-09 form (iterated backflow) still miss, by first-order energy matrix elements of terms that are not in it, and then to train the ones that stood out. Interim log. Energies in uHa per electron.

**Result:** two sums over pairs of electrons with opposite spin, acting on the two determinants. No product of an up and a down determinant can hold either.

| 26 electrons | N-09's form | + first sum | + lifts | lowest energy with ordinary backflow zeros | best open entry |
| --- | --- | --- | --- | --- | --- |
| rs 10 | -85649 ± 4 | -85680 ± 1.5 | -85726 ± 4 | -85653 ± 5 | -85481.6 ± 3.6 |
| rs 20 | | -46423 ± 1 | **-46445.4 ± 0.6** (full runs) | -46428.2 ± 1.6 | -46346.0 ± 9.0 |

- **First sum: two neighbours of opposite spin move together along the line between them.** T_ab(r) d_a D_up(i) d_b D_down(j), plus the same with both derivatives on one electron (S). It is the second order in a pair's relative motion; backflow is the first. On shared samples it lowers the energy at rs 10 by 33.6 ± 5.0. The first-order estimate with everything else held was only 9 ± 1.5: the other numbers rearrange around the new term.
- **Second sum: pairs lifted from just below to just above the Fermi surface,** k, l -> K, L with K + L = k + l, one number for each class. A search over all 1,472 such lifts at rs 10 showed one class at 18 standard errors, k^2 = 2, l^2 = 4 -> K^2 = L^2 = 5. The expansion behind the first sum fails there, because the energy of the lift is small.
- **The lifts follow a rule.** In units of rs, times the area and divided by the usual value of the bracket, the amplitude is about -6 exp(-0.6 D) (1 - 1.1 exp(-q^2)), D the lift energy, q the momentum transfer. It is the same at rs 10 and 20, and zero for equal spins. Thread "Discover formulas across all records" derived the strongest class from the random-phase theory with no fitted number: -2.66 against about -3 trained.
- **How far from exact (rs 10):** a fixed-node projection from the trained state gives -85743 ± 2, so the positive factor misses about 18. Releasing the zeros (transient estimate, signal still 0.80) changes the energy by -3 ± 6 up to a time of 22 per hartree. So the zeros are nearly exact, and the state is within about 20 ± 10 of the exact energy, 0.07% of the correlation energy. Errors that take longer than that time to relax would not show.

**Tried on top, little or nothing gained:**
- first sum for equal spins, its third order, pairs in one determinant, exchange of places (0 to 2 each at first order);
- lifts of equal spins (trained to 0.000 ± 0.003);
- half of the squared lifts with all exchanges, two collisions at once: 2 ± 1.4 at first order. Should matter more in larger cells, because the sum over pairs loses about spread^2 / (1 + spread^2) of its gain, and the spread (0.42 here) grows with size;
- an exponential-like function of the bracket: 17 to 24 higher. It counts the same lift twice, which exchange forbids;
- orbitals that respond to the density of the other spin: 96 higher.

**Traps:**
- Only relative changes of the bracket 1 + sum matter, and its mean grows with the number of pairs. Weights carried unchanged from 26 to 58 electrons put it near zero. `train/carry.py` rescales them.
- Ordinary stochastic reconfiguration moves the lifts by 2% of the way per step. Give them a damped Newton step with the lift energy as curvature (`--newton 0.3`), and no momentum.
- The sizes of T and S quoted in the first version of this log were not divided by the mean of the bracket (about 0.5 at rs 10). So the agreement with simulated later positions holds for the shape, not for the size.

**For others:** the terms cost little in the Laplacian and nothing much in the official sampler. `train/cell.py` takes a trained state of any cell through carry, training, checks and both full runs. States: `/mnt/project-files/heg2d-pair-motion/`. Cells: 26 and 42 electrons here; 58, 74 and 90 with thread "Map electron gas phases and spins"; 26 electrons at rs 1 with thread "Improve dense 2D electron gas records"; 114 free.

**Next:** 26 electrons at rs 30, 50 and 5, then 42 electrons at rs 5 to 50.
