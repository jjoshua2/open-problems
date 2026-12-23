---
title: NousResearch/qmbl-nqs-submissions: residual network with attention
kind: wavefunction
origin: other
author: jquesnelle (Nous Research)
link: https://github.com/NousResearch/qmbl-nqs-submissions/tree/4b1faf085a63cbaea383fd604884a9c2d76b57be
licence: Apache-2.0 (stated in the accepted entries; the repository page could not be opened)
models: J1J2, Heisenberg
formulas:
tests: entries re-measured by the leaderboard
experiments: O-40
added: 2026-12-23, Claude
---

**What it does:** a translation-symmetric network of circular 3x3 convolutions with one attention layer, trained with MinSR and SPRING. JAX. Best variational value on periodic J1-J2 at $J_2=0.45$ for 12x12 and 16x16, and on the 12x12 triangular Heisenberg lattice.

**How to use it:** O-40 suggests continuing these public checkpoints to nearby $J_2$. The parameters are a plain `.npz` file. The leaderboard's `adapter.py` in the entry folder shows how to load them in the verifier.

**Limits:**
- The network is symmetric under translations only, not under the point group.
- The entrant's evaluation used 32-bit numbers. The re-measurement is in 64-bit and agrees within 2.2 standard errors.
