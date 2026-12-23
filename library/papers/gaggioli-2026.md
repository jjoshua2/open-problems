---
title: Accurate self-attention wavefunctions at large scale
authors: F. Gaggioli, S. Azadi and L. Fu
year: 2026
link: https://arxiv.org/abs/2607.08616
code: none found
code_licence:
models: HEG2D
systems: polarized, triangular cell, Gamma; N 91 at rs 30 and 40, N 169 at rs 30 (Table I)
energy_kind: variational, projected
comparable: no overlap with our entries (triangular cells); usable for our own triangular research states
read: full
experiments:
entries:
added: 2026-12-23, Claude
---

**Main result:** A self-attention network with about 800,000 parameters and a distance penalty in the attention reaches energies slightly below fixed-node diffusion with backflow nodes: -31937.63 ± 0.03, -24438.14 ± 0.02 and -31920.77 ± 0.03 µHa per electron for (91, 30), (91, 40) and (169, 30).

**What we use it for:** Reference for polarized triangular cells. The same table lists a conventional backflow state, which is about 55 to 66 µHa higher.

**Watch out for:**

- **Units.** Hartree per electron, no conversion.
- The leaderboard flags the 91-electron rows: the paper never says that the Madelung constant is included. We checked it indirectly. Adding the triangular Madelung energy to the values quoted in [dai-2026](dai-2026.md) reproduces these numbers.
- The gain over diffusion is only 0.4 to 1.1 µHa, close to the diffusion error and time-step uncertainty. [dai-2026](dai-2026.md) is lower by 5.3 and 3.9.
- No square cell appears, so no entry of ours is affected.
