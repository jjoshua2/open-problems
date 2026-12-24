---
title: Comparing Symmetrized Determinant Neural Quantum States for the Hubbard Model
authors: Louis Sharma, Ahmedeo Shokry, Rajah Nutakki, Olivier Simard, Michel Ferrero, Filippo Vicentini
year: 2026
link: https://arxiv.org/abs/2510.11710
code: none found in the text (simulations use NetKet)
code_licence: 
models: Hubbard
systems: 4x8 and 8x8, cylinder and torus, square lattice, U = 8, t' = 0, 1/8 holes
energy_kind: variational
comparable: yes for the 8x8 torus; the 4x8 cylinder matches if the leaderboard's PO row has the same open side
read: full
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** With the same transformer, a hidden-fermion determinant and a Jastrow-backflow determinant reach the same energy within errors: on the 8x8 torus -0.7454(9) and -0.7458(6), on the 4x8 cylinder -0.73342(8) and -0.7332(6) (DMRG there: -0.736329(9)). So the choice between these two forms is not what limits the energy.

**What we use it for:** (1) Averaging the output over symmetries beat building the symmetry into the network. (2) What matters for the accuracy is the *number of samples times the number of symmetry operations*: symmetry copies replace samples and make the matrix of the optimiser smaller. That softens the cost of training through an average on 4 cores, because fewer samples are needed (inference). (3) On their 8x8 torus the lowest energy was in the momentum sector (pi/2, pi/2), so averaging with equal signs is not always right.

**Watch out for:** The energies are far above the listed ones, so conclusions about physics from these states are weak. Published in Phys. Rev. B (doi 10.1103/s3kd-bc4q); I read version 2 of the preprint.

**Energies against the listed ones:** 8x8 torus: -0.7458(6) against the listed -0.7532, 0.0074 above. 4x8 cylinder: -0.73342(8) against the listed -0.736390625, 0.0030 above.

**On our CPUs:** The transformers are not for us; findings 1 to 3 are free.
