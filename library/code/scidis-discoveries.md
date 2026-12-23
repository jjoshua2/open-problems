---
title: scidis-discoveries: Lanczos-step states for t-J and Hubbard
kind: wavefunction
origin: other
author: O. Spjeldnas (scidis)
link: https://github.com/OleSpjeldnas/scidis-discoveries/tree/0b708bb185b41d2ce6ef97c34c95385a57c0c2a5
licence: MIT (stated in the pull requests; the repository page could not be opened)
models: tJ, Hubbard, J1J2, Hchain, Heisenberg
formulas:
tests: two full verifier scores per state, per the pull requests
experiments: E-133, E-134
added: 2026-12-23, Claude
---

**What it does:** projected pair and Slater-Jastrow states with two or three Lanczos steps, compiled for the verifier. **None of its entries is accepted yet**, so no official value rests on it. It is listed because its open pull request 61 is the direct competitor on our t-J cell.

**How to use it:** the t-J state is `qmbl/code/fermion_nqs/models_tj_lanczos_v2.py`. E-133 benchmarked its Hubbard version on a CPU. Our t-J entry cites the recipe only and uses none of its code or parameters.

**Limits:**
- Its t-J value (-0.663367) has two full-budget verifier scores behind it. Ours (-0.665542) is lower but has only our own sampling.
- The energies are self-reported until the leaderboard re-measures them.
