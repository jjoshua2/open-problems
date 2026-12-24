---
title: Enhancing Neural Network Backflow
authors: Kieran Loehr, Bryan K. Clark
year: 2025
link: https://arxiv.org/abs/2510.26906
code: none found in the text
code_licence: 
models: Hubbard
systems: 4x8 and 4x16 periodic square lattice, U = 8, t' = 0, 1/8 holes
energy_kind: variational
comparable: yes, both cells are listed
read: full
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** The paper compares, at a known computing cost, four ways to improve one backflow determinant on 4x16: a wider network, symmetry projection after training, one Lanczos step, and training with the projection inside. The widest plain network reaches -0.76258(1) per site after about 400 GPU-hours. Projection of a finished state, or one Lanczos step, each gain about 0.002. Training with the projection inside gains much more: 4 symmetry operations give -0.76340(2), 32 give -0.76486(2), and that last state projected afterwards on all 512 operations gives -0.76560(1). The authors conclude that a fixed budget is best spent on training the symmetrised state directly.

**What we use it for:** It is the best evidence that the order "average the finished state" is the wrong one. Even 4 symmetry operations inside the training beat doubling the network. We have averaged finished states and refitted the linear response for the average, but the index does not show that the backflow tables themselves were trained through the average.

Negative results that save us work: a Pfaffian in place of the determinant is only about 11% better at equal width on this cell; several independently optimised determinants gave no gain; choosing one representative configuration per symmetry class (cheap symmetrisation) *raises* the energy; and the fixed-node diffusion energy does not follow the variational one, so it cannot be used to pick a state.

**Watch out for:** The percentages in the paper are shares of the remaining gap to the authors' own extrapolated energy (-0.76748 on 4x16), not to an exact one. Training cost grows in proportion to the number of operations. The energy for training through all 512 is given as a percentage in the text I read (75% of the gap), so I quote no energy for it.

**Energies against the listed ones:**

| cell | theirs | listed | difference |
|---|---|---|---|
| 4x8 periodic, 14+14 | -0.768337(2) | -0.768337(2), the same result | 0 |
| 4x16 periodic, 28+28 | -0.76560(1) | -0.766455(14) | +0.0009 |

**On our CPUs:** Networks with hidden width up to 8,192 and 200 to 3,000 GPU-hours are not for us. The recipe is: 4 to 8 operations inside training, the rest afterwards. On 4 cores the cost of each amplitude grows by the same factor of 4 to 8 (inference).
