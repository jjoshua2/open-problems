---
title: Fixed-node compression and energy tests for a triangular density mesh
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/9402be1c96c87d7f1dedfee45be4d01548e8fb97/research/heg-periodic-fields/day/compress.py
licence: Apache-2.0
models: HEG2D
formulas: density-mesh-compression, crystal-density-mesh
tests: Q-06. Three 128-electron fits at 30 and 32, residual of gradient projection below 1e-7, then paired scores at both twists.
experiments: Q-06
added: 2026-12-24, Codex
---

**What it does**

[The basis lift](https://github.com/jjoshua2/open-problems/blob/9402be1c96c87d7f1dedfee45be4d01548e8fb97/research/heg-periodic-fields/day/densities.py) expresses the old interpolant exactly on a full mesh. The reverse operation is an empirical [gradient projection](../formulas/density-mesh-compression.md). Both use the original large cell. All other coefficients stay fixed.

**Running it**

Follow [the replay](https://github.com/jjoshua2/open-problems/blob/9402be1c96c87d7f1dedfee45be4d01548e8fb97/research/heg-periodic-fields/day/README.md) through the gasfull stage, including the independent repeat of the 32 crystal trials. Source day/env.sh and run `research_cpu day/compress.py` in the research root. Input keys come from the train field of thirdP, thirdS and mesh128. The test banks have prefixes verifyP, verifyS and dense128t.

**Limits**

[Compressed results](https://github.com/jjoshua2/open-problems/blob/9402be1c96c87d7f1dedfee45be4d01548e8fb97/research/heg-periodic-fields/day/data/compressed.json) include signed weight fractions and peaks. Check tails before interpreting small paired gains. The largest crystal ratio reaches 152.
