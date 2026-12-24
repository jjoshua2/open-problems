---
title: Basis-free neural-network geminal and Jastrow factors for variational Monte Carlo
authors: J. Kessler, T. D. Kühne
year: 2026
link: https://arxiv.org/abs/2605.17083
code: none given
code_licence:
models: Hsheet, H2, H4
systems: H2; four hydrogen atoms in rectangles and in a square of side 2.4 bohr; four atoms on a circle of radius 3.2843 bohr; free space
energy_kind: variational
comparable: yes for the square of side 2.4 bohr
read: full
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** one pairing determinant, with the pair function given by a neural network, times a neural-network Jastrow over all particles. It comes within about 1 mHa of or below cc-pVQZ FCI for compact H4 without a basis set.

**What we use it for:** this is the source of the listed 2.4 bohr square. It is the closest published relative of our pairing state and shows where one pairing determinant stops. It is good enough for compact H4 but leaves at least 2 mHa on the wide circle, so several determinants or backflow are needed there. A larger Jastrow network helped more than a larger pair network, which stopped improving at about 18 by 18.

**Watch out for:** the abstract's accuracy statement refers to compact shapes. The FCI comparison is in a finite basis and so is not a lower bound.

**Energies against the listed ones:** one cell matches.

| Cell | Theirs | Listed | Difference |
|---|---|---|---|
| `Hsheet/square_4_O_R2.4_none` | -0.52763 (total -2.11052(1)) | -0.52763 | 0 |

Our claimed -0.5282104(74) is 0.58 mHa per atom lower.

**On our CPUs:** networks of 27 by 27 (pair) and 66 by 66 (Jastrow), run on 40 CPU threads for 600 cycles of 250 Adam steps. It would fit our machines, but our state already does better. The transferable idea is to spend added parameters on the Jastrow before the pair function.
