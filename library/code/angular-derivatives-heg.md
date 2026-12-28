---
title: Local rotation invariants with analytic gradients and traces
kind: kernel
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/wide.cpp
licence: Apache-2.0
models: HEG2D
formulas: saturated-local-moments, moment-product-trace
tests: Explicit images, finite differences, coincidence, wraps and shared cubic traces at 128. The first coarse stencil failure is retained.
experiments:
experiment_log: X-heg-flex-tail
added: 2026-12-28, Codex
---

[Cubic kernel](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/angular.cpp) and [fourth-degree extension](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/wide.cpp) compute centered neighbor moments in a triangular cell. Optional model weights contract the gradient in one reverse pass. The fourth-degree trace computes complex derivative products once per center. The [basis wrapper](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/wide.py#L25-L88) identifies permutations and conjugates. First derivatives can be requested without a trace.

Build the original kernel before the extension. Run the [point and signed checks](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/checks.md) and the [597-feature controls](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/data/wideControl.json). The minimum-image disk must fit inside the centered cell. Coordinate scale, harmonic range and radial functions are implementation choices. Recheck these for any new cell.
