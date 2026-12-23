---
title: Phase diagram of the low-density two-dimensional homogeneous electron gas
authors: N. D. Drummond and R. J. Needs
year: 2009
link: https://doi.org/10.1103/PhysRevLett.102.126402
code: none given
code_licence:
models: HEG2D
systems: fluid up to 162 electrons (unpolarized) and 109 (polarized), twist averaged; triangular crystals up to 121; rs 15 to 50
energy_kind: projected, extrapolated
comparable: no: Table I holds diffusion energies extrapolated to infinite size
read: part
experiments:
entries:
added: 2026-12-23, Claude
---

**Main result:** Diffusion Monte Carlo with Slater-Jastrow-backflow fluids and Gaussian-orbital crystals. The unpolarized fluid turns into an antiferromagnetic triangular crystal at rs = 31 ± 1, and near rs 38 the crystal becomes ferromagnetic. No polarized fluid is stable. Read from arXiv 1002.2101.

**What we use it for:** Physical context for our crystal tests and for the choice of antiferromagnetic order near the transition.

**Watch out for:**

- The transition density has moved since: rs 35 ± 1 in [azadi-2024](azadi-2024.md) and 37 ± 1 in [smith-2024](smith-2024.md).
- The best Gaussian exponent depends on what is minimised. For 64-electron crystals it is about $0.071 r_s^{-3/2}$ (ferro) and $0.082 r_s^{-3/2}$ (antiferro) in the diffusion energy, and roughly twice that in the variational energy at rs 40. An exponent copied from diffusion runs is a poor start for a variational crystal.
- Orbital tests at rs 30 give variational values for a ferromagnetic crystal with small errors, but in a triangular cell that is not one of our entries.
