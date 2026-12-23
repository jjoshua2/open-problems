---
title: DeepSolid: periodic neural wave functions
kind: wavefunction
origin: other
author: X. Li, Z. Li, J. Chen (ByteDance)
link: https://github.com/bytedance/DeepSolid/tree/812a2b85947b33da1913b3ff0afeedf2e3486394
licence: Apache-2.0
models: HEG3D, Solid
formulas:
tests: small test/ folder in the repository
experiments:
added: 2026-12-23, Claude
---

**What it does:** FermiNet-style wave functions for periodic solids, with smooth periodic distance features and twisted boundary conditions. JAX. It has six 3D electron-gas rows, and the best variational value on the 54-electron simple cubic cell at $r_s=0.5$.

**How to use it:** its periodic distance is an alternative to the sine-based one in our fields. The Nature Communications paper (2022) describes it.

**Limits:** written for JAX 0.2.26 and Python 3.9, so it won't run next to the current verifier. Its README names the Laplacian as the bottleneck. A forward-Laplacian package such as [folx](folx.md) is the newer answer to that.
