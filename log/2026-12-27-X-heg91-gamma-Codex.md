---
item: X-heg91-gamma
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: refit
core_hours: 1.1
gain: none
date: 2026-12-27
system: 2D HEG triangular N91 91+0 rs40 Gamma
outcome: failed
evidence: own sampling
branch: codex/heg-cross-motion
commit: feb8263f56564071504af11460f0a102da88ca9a
pr: none
---

[Report and replay](https://github.com/jjoshua2/open-problems/tree/feb8263f56564071504af11460f0a102da88ca9a/research/heg-periodic-fields/gamma91) · [Parameters](https://github.com/jjoshua2/open-problems/tree/feb8263f56564071504af11460f0a102da88ca9a/research/heg-periodic-fields/day/data/g91C.json) · [Test on C](https://github.com/jjoshua2/open-problems/tree/feb8263f56564071504af11460f0a102da88ca9a/research/heg-periodic-fields/gamma91/data/shiftg91testCg0.json) · [Earlier liquid training](2026-12-25-X-triangular-gas-2d-169-Claude.md)

**Frozen crystal loses.** Against −24442.0227 ± .07906 µHa/e, trial C gave −24426.740 ± .188 pinned on new chains and −24430.104 ± .235 with signed continuous translation projection. The latter misses by 11.919 ± .248. Projecting the origin saved 3.364 ± .107, about one fifth of the initial deficit. Keeping only a 5 by 5 grid left 1.499 ± .040 of center-of-mass kinetic energy. A seven-point moving origin gave an inconclusive difference from the continuous integral. Neither grid is a direct confirmation.

Transferred from 128/33, fitted motion and amplitude twice, using independent chains for subsequent evaluation. The second fit predicted .423 saving but the new pinned samples were .407 higher. B's projected number also lost by 11.35. Do not select B without another test. An independent JAX trace and Ewald check covered the transfer only. The first pilot writer failed and the same-seed retry counted once. The cusp test exposes a small backflow slope error. Repair it with a short compact term, then recheck at several orientations. No evidence it accounts for the large gap. No submission or melting inference. Previous −24438.3 was a separate training estimate for a fluid.

[Projection](../library/formulas/translation-projected-energy.md) · [Grid](../library/formulas/translation-grid-momentum.md) · [Origin stencil](../library/formulas/bragg-origin-stencil.md) · [Weights](../library/formulas/auxiliary-translation-weights.md) · [Shift code](../library/code/gamma-crystal-translations.md) · [Stencil code](../library/code/bragg-origin-crystal.md) · [Cusp](../library/formulas/pair-cusp-with-backflow.md).
