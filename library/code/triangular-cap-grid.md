---
title: Paired twist optimization and size-scaled capped triangular fluid
kind: optimizer
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/campaign.py
licence: Apache-2.0
models: HEG2D
formulas: noisy-kinetic-metric-step, extensive-residual-ceiling, averaging-density-iterates, smooth-ceiling-on-scalar-gate, crystal-density-mesh, gated-pair-dipole-quadrupole-block
tests: Fresh direct comparisons at 64 and 128, four densities, both final twists. Independent gradients, kinetic traces and Ewald sums at both sizes.
experiments:
experiment_log: X-heg-cap-grid
added: 2026-12-25, Codex
---

Use [the plan](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/plan.md) and [replay](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/replay.sh) from the research root. The [optimizer](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/optimize.py) centers forces within each twist and solves the joint damped kinetic metric with a Schur complement. The [independent reference](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/oracle.py) reconstructs the real inversion pairs and full density basis. The [static stress screen](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/crowd.py) cannot guarantee global sampling.

Identical budgets cover new updates. Earlier parent training differed. The crystal objective is pinned during fitting, with signed translation restored at measurement. The empirical node-moving metric can be heavy-tailed. The direct tests carry the energy evidence.

[Implementation](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/campaign.py#L14-L88) on `codex/heg-cap-grid`.

[Experiment X-heg-cap-grid](../../log/2026-12-25-X-heg-cap-grid-Codex.md).

For the updated 64 and 128 fits use [checkrefits.sh](https://github.com/jjoshua2/open-problems/blob/8802d3624878922c76f9a2683d6a86c9e8aa87ed/research/heg-periodic-fields/grid/checkrefits.sh) with the [point audit](https://github.com/jjoshua2/open-problems/blob/8802d3624878922c76f9a2683d6a86c9e8aa87ed/research/heg-periodic-fields/grid/verify_refits.py) after the integrity stage. The fitted states use a separate parent check from the frozen cap.
