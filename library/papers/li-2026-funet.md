---
title: Scaling universal Fermi network toward ground states: a diffusion Monte Carlo assessment
authors: Y.-S. Li, S. Poldmaa, T. Ong, A. Abouelkomsan, T.-R. Chang, H. Lin and L. Fu
year: 2026
link: https://arxiv.org/abs/2607.25872
code: none found
code_licence:
models: HEG2D, QDot2D
systems: polarized N 16, hexagonal cell, rs 30 (Table III); four electrons in a quantum dot in a field
energy_kind: variational, projected
comparable: no overlap with our entries (16 electrons, hexagonal cell)
read: part
experiments:
entries:
added: 2026-12-23, Claude
---

**Main result:** Complex "Fermi Sets" states, with a few determinants weighted by symmetric networks, followed by fixed-phase diffusion. As the network grows from 25,000 to 50,000 parameters the variational energy falls from -31895.09 to -31990.69 µHa per electron and the remaining diffusion gain shrinks from 16.3 to 5.7.

**What we use it for:** A clean way to judge a trial state: the drop from variational to diffusion energy measures the amplitude error only.

**Watch out for:**

- A small diffusion gain does not prove the state is exact. The fixed-phase energy itself still falls by 85 µHa between the smallest and the largest network, so the phase error was large and may still be.
- The benchmark line in Table III (-0.031880 ± 0.000015, credited to Tanatar and Ceperley) is not a value for this cell as far as we can tell: the finite cells we know from [tanatar-1989](tanatar-1989.md) are square and start at 21 electrons. "Below the benchmark" says little.
- Units are hartree per electron.
