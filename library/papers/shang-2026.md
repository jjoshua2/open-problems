---
title: Multi-reference variational states resolve stripe selection and local d-wave pairing in the Hubbard model
authors: Honghui Shang, Jinlong Yang
year: 2026
link: https://arxiv.org/abs/2611.16430
code: none found in the text
code_licence: 
models: Hubbard
systems: 16x4, 16x16, 32x32 periodic square lattice, U = 8, t' = 0 and -0.2, 1/8 holes
energy_kind: variational
comparable: yes, it holds two listed values, but their errors are large
read: part
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** A sum of several mean-field states, with different stripe periods or with the same stripes shifted, is pushed towards the ground state by a trained sequence of auxiliary fields and is then projected onto symmetries. Per site: 16x16 at t' = -0.2 -0.7466(38), 32x32 at t' = -0.2 -0.7476(37), 16x16 at t' = 0 -0.7589(19) and 32x32 at t' = 0 -0.7577(26).

**What we use it for:** On 16x4 at t' = -0.2, adding the shifted copies of the stripe pattern with their right signs and **optimising again** lowers the energy by about 0.003 per site below the pinned pattern. That agrees with the two Loehr and Clark papers. The gain falls roughly as one over the number of sites, so averaging is a tool for cells up to about 150 sites, not for 16x32 (the last step is my inference). The paper also finds stripes 4 apart far below stripes 8 apart on that cell.

**Watch out for:** The two listed values have errors of 0.004 per site, more than ten times the differences that matter here. A lower mean from such a run cannot be told apart from Chen et al., whose errors are 0.00001 (2610.30321). We should aim at -0.746433(13) for 16x16 and -0.746328(6) for 32x32. I read the main text and methods.

**Energies against the listed ones:** 16x16 and 32x32 at t' = -0.2 are the listed values themselves. At t' = 0, 16x16 is 0.0012 above the listed -0.760115(11) and 32x32 is 0.0010 above the listed -0.758727(33), both inside the paper's errors.

**On our CPUs:** Log psi is available only as a noisy average over fields, so our verifier cannot score such a state. Only the idea of summing shifted patterns is usable.
