---
title: Uniform-Charge-Density d-Wave Superconductivity in the Pure t-J Model at 1/8 Doping on an Infinite Cylinder
authors: Guangyu Yu, Zheng Zhu
year: 2026
link: https://arxiv.org/abs/2609.37191
code: none given
code_licence:
models: tJ
systems: infinite cylinder, 8 sites around, 16-site unit cell, J=0.4, 1/8 holes; also 6 around at 1/6 holes
energy_kind: none
comparable: no: infinite length, and the paper prints no ground-state energy, only energy changes with a twist
read: part
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** With no open ends to pin a stripe, the 8-wide cylinder at 1/8 holes has a uniform hole density and d-wave pairing. Pair correlations fall as distance to the power -1.30. The same method does find stripes on the 6-wide cylinder at 1/6 holes. The bond dimension goes up to 12,000.

**Energies against the listed ones:** no cell matches, and there is no energy to compare.

**What we use it for:**

- Choice of trial state by boundary. Open cells favour an axial stripe ([Wang et al. 2026](wang-pdw-peps-2026.md)). On cells that wrap around, a uniform paired state is a serious candidate. This supports the uniform pairing base of our entry for tJ/square_64_P_h8_J0.4, where the coupling and hole density are the same (our inference).
- The pairing has two parts on the bonds around the cylinder: a uniform one (0.00038) and one that alternates from row to row (0.00020). The authors expect the alternating part to vanish at infinite bond dimension. It could still be a cheap extra parameter in a finite pairing state (our idea, untested).
- Spin correlations peak at 7/8 of the antiferromagnetic wave vector along the cylinder, so they are slightly incommensurate but short-ranged. A spin Jastrow factor should be free to take that form.

**On our CPUs:** The method no. The two hints above cost a few parameters in a state we already have.

**Watch out for:**

- The unit cell allows a density period of 2 only. Longer stripes would have to show up in the correlation functions; the authors argue that they don't.
- Jiang, Scalapino and White (2021) find stripes on open-ended 8-wide cylinders at the same coupling. The question is not settled.
