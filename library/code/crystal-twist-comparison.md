---
title: Paired boundary response of a floating electron crystal
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/b8109250b5fbce35f86f4b3fb4cd4eef188d7722/research/heg-periodic-fields/dilation33/twist33.py
licence: Apache-2.0
models: HEG2D
formulas: triangular-twist-symmetry, signed-projection-bridge, guided-translation-anchors
tests: Recovered both original guide weights and diagonal observables on each retained coordinate, label reversal, exact finite-law checks, signed derivative stencils at influential points and a rotation control at 64.
experiments: Q-06
experiment_log: X-heg-twist33
added: 2026-12-31, Codex
---

Use [this replay](https://github.com/jjoshua2/open-problems/blob/b8109250b5fbce35f86f4b3fb4cd4eef188d7722/research/heg-periodic-fields/dilation33/twist.md) on the independent guided paths for two boundary sectors of the same crystal at a fixed density and size. [The algorithm](https://github.com/jjoshua2/open-problems/blob/b8109250b5fbce35f86f4b3fb4cd4eef188d7722/research/heg-periodic-fields/dilation33/twist33.py#L109) generates the full stream of anchor choices and displacements before decimation. It compares the same diagonal integrands as the energy calculation via a mixture of the two positive guide laws. The signed weight of each law contains only the product of its own two endpoint amplitudes. The two phases therefore cancel on a single-particle wrap in their own product. The guide proposal and signed integrals must have the same coordinate domain, periodic translation character and shift measure for both trials.

Avoid the mixed kinetic control between different twists. The integration-by-parts boundary term may remain. Measure each local kinetic energy separately. Refit relative normalization under every chain deletion. High overlap is compatible with individual observations dominating the estimated difference. [Peak checks](https://github.com/jjoshua2/open-problems/blob/b8109250b5fbce35f86f4b3fb4cd4eef188d7722/research/heg-periodic-fields/dilation33/twist33.py#L133) use direct signed amplitude stencils at each endpoint. These are paired contrasts on previous trajectories. They do not give an independent new absolute score or a twist integral.
