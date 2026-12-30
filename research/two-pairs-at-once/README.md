# Two pairs moving at once: does the pair factor 1 + x break down in large cells?

Prepared by an AI system (Claude), 2026-12-25, thread "Plan new physics for new records". Measured in the last hour of a burst, so the numbers are first estimates. Energies in microhartree per electron. Programs: this folder; paths inside them are those of the machine they ran on.

## The question

Our pair-motion state is psi = e^U (1 + x) D_up D_dn, where x is an operator: joint motion of two electrons of opposite spin, plus pairs lifted over the Fermi surface. One factor 1 + x allows *one* such event in the whole cell. In a large cell several happen at the same time in different places, and the right form is a product over places, exp(x) with every electron used once. The same flaw is known from chemistry: configuration interaction with double excitations against coupled clusters.

For independent events the loss has a simple size. Let s be the relative spread of 1 + x on the state without it (s^2 = <x^2>/<x>^2 - 1, x with its constant). Then 1 + x holds the share **1 - s^2** of the energy that exp(x) would give.

## Measured spread s

| Cell | rs | s | s^2 |
|---|---:|---:|---:|
| 18 electrons | 1 | 0.08 | 0.01 |
| 26 | 1 | 0.25 | 0.06 |
| 42 | 1 | 0.14 | 0.02 |
| 114 | 1 | 0.20 | 0.04 |
| 26 | 10 | 0.36 | 0.13 |
| 26 | 20 | 0.35 | 0.12 |
| 26 | 30 | 0.40 | 0.16 |
| 42 | 10 | 0.38 | 0.14 |
| 42 | 20 | 0.45 | 0.20 |
| 42 | 30 | 0.49 | 0.24 |
| 42 | 50 | 0.57 | 0.32 |
| 114 | 20 | 1.06 (96 samples only) | about 1 |

384 to 512 samples each, 96 at 114 electrons.

**A second sign of the same thing**, from thread "Train one state for many electron-gas cells" (2026-12-25): with its shared numbers 1 + x has the wrong sign on 2 to 3% of the samples at 26 and 42 electrons, but on 10 to 16% at 58 and 74.

## The next order, exactly

exp(x) to second order is 1 + x + x x / 2, where x x means the operator applied twice to the two determinants. It is cheap in principle:

- **Joint motion twice.** Let G_ik^a be the derivative of row i of a determinant times column k of its inverse, g_i = G_ii, S_i the second derivatives of row i, and U_ik^ac = g_i^a g_k^c - G_ik^a G_ki^c for i ≠ k, S_i^ac for i = k; V the same for the other spin; T_ij^ab the pair function. Then x x D D / (D D) = sum over i, k of U_ik (T V T^t)_ik: two matrix products.
- **Two lifts.** With u_Kk the ratio of determinants after replacing wave k by K, v_Ll for the other spin and C the amplitudes: X^2 - tr(P P) - tr(R R) + tr(W W), with P_kk' = sum over K of A_Kk u_Kk', A_Kk = sum over L, l of C v_Ll, R the same with the spins exchanged, and W_(kl)(k'l') = sum over K, L of C_KkLl u_Kk' v_Ll'. The subtractions are what makes two lifts of the same electron or into the same wave vanish; without them psi would diverge where a determinant is zero.
- **One of each:** the joint motion applied to the state with the lift, from its second derivatives.

Checked: the operator form of the joint motion agrees with `state.py` to five digits on 16 samples.

## What it would gain: not settled

| Cell | Method | Gain |
|---|---|---:|
| 26 and 42 electrons, rs 30 | two lifts, one-move curvature (`qmbl-heg2d-pair-motion/train/two_collisions.py`, 24 December) | 0.1 to 0.2 |
| 26, rs 10 | all second-order terms, one-move curvature, 768 samples | 1 to 2 |
| 26, rs 1 | the same, 1,536 samples | 13 to 19 |
| 26, rs 1 | two lifts, true local energies of every function (`lin.py`), 576 samples | 51 ± 72, best factor 0.38 (0.5 if x were exactly right) |

- **The first three rows are lower limits.** Functions that move the zeros of psi grow like 1 / psi next to a zero. The one-move curvature counts their jump across the zero as a cost, although the state itself passes smoothly. At rs 1 one hundredth of the walkers made up two thirds of that cost. `lin.py` has no such error, but it needs about 10,000 samples at 26 electrons, rs 1 for an error of 15: about an hour on 4 free cores.
- **The spread s is no measure of the loss** in small dilute cells: s^2 = 0.24 at 42 electrons, rs 30, but the gain there is small. Most of s comes from places next to the zeros of D_up D_dn, where x is large by itself. The formula 1 - s^2 holds only for independent events far from zeros.
- **Large cells are untested** and are where the effect must grow: s is 1.06 at 114 electrons, rs 20.

## Next

1. `lin.py` at 26 electrons, rs 1 with 10,000 samples. `python lin.py STATE.npz OUT.npz CHUNKS 192`, then `python eig.py OUT.npz`. States: `/mnt/project-files/heg2d-dense/pair-motion/26_1.npz`.
2. If the gain is above 30: the same at 42 electrons, rs 1, and at 114 electrons with the lifts as a law (12 numbers), where the sums over waves must be written per transfer q.
3. Only then write it into the engine, as one more number in front of the second-order term.

## Update, 2026-12-30: rs 10, 26 against 42 electrons

`linx.py` is `lin.py` that also saves the positions, `five.py` adds the spin-0 part psi0 = (1 - c S^2) psi on the same samples.

| Cell | Samples | Two lifts beyond the best weights of the old functions |
|---|---:|---:|
| 26 electrons, rs 10, seed 82 | 1,536 | 13.7 ± 2.4 |
| 26 electrons, rs 10, seed 83 | 3,648 | 11.1 ± 2.4 |
| the same samples, with psi0 as a further function | 3,648 | 5.2 ± 1.5 |
| 42 electrons, rs 10 | 1,344 | 1.9 ± 1.2 |

The entries at rs 10 already use psi0, so 4 to 5 are left at 26 electrons and about 2 at 42. The gain per electron does not grow with the size here. Not built into the engine.
