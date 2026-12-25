---
title: Kinetic guide with HMC and independent checks for capped fluids
kind: sampler
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/umbrella.py
licence: Apache-2.0
models: HEG2D
formulas: kinetic-guide-distribution, three-shift-kinetic-identity, signed-kinetic-controls
tests: Eight independent guide checks on refitted fluids at N=64 and 128. All raw residuals were within two chain standard errors of zero.
experiments:
experiment_log: X-heg-cap-grid
added: 2026-12-25, Codex
---

Use [first](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/first.sh) and [rest](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/rest.sh). The [earlier guide](kinetic-guide-sampler.md) uses an energy cutoff. The present c is in squared scaled gradient units, so multiply by K to obtain that cutoff. The code combines tapered HMC and a Gaussian random walk. Both acceptance ratios use the full modified target. The original identities are recovered with bounded weights.

The [MALA control](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/mala.py) needs a long step ramp from crowded starts. Two chains stayed fixed under a shorter ramp. The [three-shift calculation](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/mixture.py) reuses existing configurations and can still have large tails. [Test report](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/umbrella.md).

[Implementation](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/umbrella.py#L12-L136) on `codex/heg-cap-grid`.

[Experiment X-heg-cap-grid](../../log/2026-12-25-X-heg-cap-grid-Codex.md).
