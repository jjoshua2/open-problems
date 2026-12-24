---
title: Restart populations and a smooth gate intervention for plane-wave fluids
kind: sampler
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/9402be1c96c87d7f1dedfee45be4d01548e8fb97/research/heg-periodic-fields/day/gasrestart.py
licence: Apache-2.0
models: HEG2D
formulas: smooth-ceiling-on-scalar-gate, gated-pair-dipole-quadrupole-block
tests: Q-06 recovered spatial movement above 82 percent under a smaller HMC step, but mean energy separation above 2500 microhartree per electron persisted. Reran with the preceding parent and with the smooth limit.
experiments: Q-06
added: 2026-12-24, Codex
---

**Protocol**

The [fourth gas fit](https://github.com/jjoshua2/open-problems/blob/9402be1c96c87d7f1dedfee45be4d01548e8fb97/research/heg-periodic-fields/day/fourth.sh) produced markedly different populations in one path at twist 10 and four at 11. The restart driver alternates snapshots from chains with fewer than 20% changed energies and other chains, then draws new momenta and acceptance uniforms. The [spatial check](https://github.com/jjoshua2/open-problems/blob/9402be1c96c87d7f1dedfee45be4d01548e8fb97/research/heg-periodic-fields/day/movement.py) is independent of spin-label permutations. The intervention [changes the amplitude](../formulas/smooth-ceiling-on-scalar-gate.md) while holding the orbitals fixed.

**Limits**

The split test uses starts selected for diagnosing a specific previous failure. Equal allocation is arbitrary. It provides no equilibrium estimate if histories persist. Use the [restart diagnostics](https://github.com/jjoshua2/open-problems/blob/9402be1c96c87d7f1dedfee45be4d01548e8fb97/research/heg-periodic-fields/day/data/capTest.json) and retain both groups. The original trigger was empirical. More mobility does not demonstrate mixing.

**Independent confirmation**

[Dispersed new chains](https://github.com/jjoshua2/open-problems/blob/bbf548e0a2c8a48ac538d9097109744593ce30ce/research/heg-periodic-fields/day/data/capFinal.json) on the modified amplitude reproduced the advantage over the tested crystal on both twists. The [time-block sensitivity](https://github.com/jjoshua2/open-problems/blob/bbf548e0a2c8a48ac538d9097109744593ce30ce/research/heg-periodic-fields/day/capblocks.py) computes separate influence variances for the independent jobs.
