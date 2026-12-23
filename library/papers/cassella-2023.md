---
title: Discovering quantum phase transitions with fermionic neural networks
authors: G. Cassella, H. Sutterud, S. Azadi, N. D. Drummond, D. Pfau, J. S. Spencer and W. M. C. Foulkes
year: 2023
link: https://doi.org/10.1103/PhysRevLett.130.036401
code: https://github.com/google-deepmind/ferminet
code_licence: Apache-2.0 (LICENSE file at commit e9d5a60)
models: HEG3D
systems: N 14 unpolarized, cube, rs 0.5 to 5; N 27 polarized, bcc cell, rs 0.2 to 90
energy_kind: variational, projected
comparable: same conventions; no density in common with our 14-electron entries, and no 27-electron entry of ours
read: part
experiments:
entries:
added: 2026-12-23, Claude
---

**Main result:** FermiNet with periodic inputs describes both the fluid and the crystal of the 3D gas. For 27 polarized electrons the density orders by itself from about rs 2 in this small cell. Read from arXiv 2202.05183.

**What we use it for:** Reference values and public code for a periodic neural state. The gas example is `ferminet/configs/heg.py`.

**Watch out for:**

- **Table I prints correlation energies**, so the Hartree-Fock energy of the same cell must be added.
- Ordering at rs 2 is an effect of 27 electrons in a bcc cell, not a transition density.
- At low density FermiNet (-8496 µHa per electron at rs 90) stays above backflow diffusion with crystal orbitals (-8513.7). Later states are lower.
- Block and dense determinants differ by about 1.8 mHa at rs 2 (total for 14 electrons), so say which was used.
