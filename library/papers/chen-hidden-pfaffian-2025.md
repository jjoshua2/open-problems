---
title: Neural Network-Augmented Pfaffian Wave-functions for Scalable Simulations of Interacting Fermions
authors: Ao Chen, Zhou-Quan Wan, Anirvan Sengupta, Antoine Georges, Christopher Roth
year: 2025
link: https://arxiv.org/abs/2507.10705
code: no link found in the text (simulations use the Quantax and lrux libraries)
code_licence:
models: Hubbard
systems: 4x4, 4x8, 4x12, 4x16 periodic square lattice, U = 8, t' = 0, 1/8 holes, and attractive U
energy_kind: variational
comparable: yes, 4x8, 4x12 and 4x16 are listed
read: part
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** Extra hidden electrons are added to a Pfaffian. The result is the same as a Pfaffian whose pair function is corrected by a low-rank matrix that depends on the configuration, and it can be updated quickly after a hop. Per site at 1/8 holes: 4x8 -0.76690(1), 4x12 -0.76608(1), 4x16 -0.76413(3), with only about 150,000 parameters (600,000 for the stripe state).

**What we use it for:** (1) *Start with a pair field even where no pairing survives.* On 4x16 a d-wave field of 0.2 in the starting mean-field state lowered the final energy from -0.76256 to -0.76413. Our index says that pairs gain nearly nothing at t' = 0, but as an addition to a finished stripe; as a starting point for training this is a separate test. (2) *Fewer symmetry terms.* If the state repeats with a unit cell, the sum over all shifts needs only the shifts inside one unit cell; the others are equal up to a sign. For stripes 4 apart with spin period 8, checkerboard order leaves few independent shifts, which makes training through the average affordable.

**Watch out for:** Later work is lower on all three cells. I read the main text and appendices, not the published PNAS version.

**Energies against the listed ones:**

| cell | theirs | listed | difference |
|---|---|---|---|
| 4x8, 14+14 | -0.76690(1) | -0.768337(2) | +0.0014 |
| 4x12, 21+21 | -0.76608(1) | -0.7662 | +0.0001 |
| 4x16, 28+28 | -0.76413(3) | -0.766455(14) | +0.0023 |

**On our CPUs:** 100, 200 and 1,500 H100 GPU-hours for the three cells, 16,384 samples and about 10,000 steps. Not affordable, although the parameter count is small. A low-rank correction of our pair function with 2 to 4 hidden electrons driven by local features is an affordable version (inference).
