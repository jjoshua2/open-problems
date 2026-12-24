---
title: Neural Network Discovery of Paired Wigner Crystals in Artificial Graphene
authors: C. Smith, Y. Yang, Z.-Q. Wan, Y. Chen, M. A. Morales and S. Zhang
year: 2026
link: https://arxiv.org/abs/2602.16798
code: none found
code_licence:
models: other
systems: 2D electrons in a honeycomb potential, one quarter filling, rs 10, 18 electrons on 6x6 cells
energy_kind: variational, projected
comparable: no, an external potential is present
read: part
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** In a honeycomb potential the electrons form a crystal of singlet pairs. The message-passing state finds it better when the single determinant is replaced by a pairing determinant, whose pair function is a product of trainable up and down orbitals, each a free mix of plane waves. In their energy unit W the variational energy falls from -2.2865(2) to -2.2999(2) at potential strength 4, and from -3.5482(2) to -3.5515(2) at strength 8. Diffusion Monte Carlo with a plain Jastrow state and orbitals taken from the network gives -2.3007(2), below the full network's variational value.

**What we use it for:** Two ideas. Trainable pair orbitals are more flexible than the fixed pairing shapes we tried (our reading of the index). And good orbitals with a simple correlation factor can rival a large network after projection, so we should first test improved orbitals and only then add layers.

**Watch out for:**

- The supplement table that repeats the diffusion energies is labelled strength 2, but its numbers fit strength 4.
- The external potential makes the pairs. The authors note that the paired crystal is not stable in the uniform gas, so the gain does not carry over to our cells as it stands.
- A free mix of plane waves breaks translation. In a uniform cell the total momentum must then be restored.

**Energies against the listed ones:** No cell matches.

**On our CPUs:** The paper uses 1,024 samples, 20 sampling moves per step and SPRING with momentum 0.9. Only the pair-orbital idea fits our budget. We already used sums of pairing determinants in the fluid at 26 electrons, rs 30 (E-096, -31962.1 ± 1.4 µHa per electron). Our present state without them is lower there (-32015.0 ± 0.3), so the prospect is small (our inference).

**Read:** nearly all, supplement included.
