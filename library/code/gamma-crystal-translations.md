---
title: Compare a finite translation grid with continuous projection at 91 electrons
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/gamma91/shift91.py
licence: Apache-2.0
models: HEG2D
formulas: translation-grid-momentum, translation-projected-energy, bounded-translation-anchors, signed-kinetic-controls, stratified-signed-chain-errors
tests: Identity grid recovers pinned energies on the pilot. On test C, the continuous estimate of center-of-mass motion agrees with zero and the finite 5 by 5 estimate is positive.
experiments:
experiment_log: X-heg91-gamma
added: 2026-12-27, Codex
---

**What it does.** [shift91.py](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/gamma91/shift91.py#L13-L75) on `codex/heg-cross-motion` uses pinned 91-electron Gamma draws to estimate a [subgroup projection](../formulas/translation-grid-momentum.md) and continuous Haar projection. It normalizes the shift proposal separately for each finite grid, retains both endpoint signs and reports center-of-mass motion alongside the kinetic consistency check. The paired gain is pinned minus projected energy.

**How to use it.** From the HEG research root, build the native evaluator with [build91.py](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/gamma91/build91.py) and generate a pinned bank using [sample91.py](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/gamma91/sample91.py). Keep the fitted model in day/data and the matching bank in work/day. Then run

```bash
source gamma91/env.sh
research_cpu gamma91/shift91.py BANK 1 5 0
```

Grid 1 checks the identity, grid 5 samples a subgroup of 25 shifts and 0 requests continuous shifts. Keep the separate gamma91/data/shift*.json files. The [identity check](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/gamma91/data/shiftg91pilotg1.json) used the pilot. On the independent C bank the [5 by 5 grid](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/gamma91/data/shiftg91testCg5.json) saved 2.028 ± .106 µHa/e and [continuous averaging](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/gamma91/data/shiftg91testCg0.json) saved 3.364 ± .107. Each uncertainty uses chain deletion for that gain. The two gains share draws.

**Limits.** These research estimates refer to the corresponding projected states. The continuous estimate still missed the reference by 11.919 ± .248 µHa/e. It cannot establish the energy of a [callable moving-origin state](bragg-origin-crystal.md). Check the signed primitive translations anew when changing sites or boundary phases.

[Experiment X-heg91-gamma](../../log/2026-12-27-X-heg91-gamma-Codex.md).
