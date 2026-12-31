---
title: Transfer a locked angular update between electron counts
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/share33.py
licence: Apache-2.0
models: HEG2D
formulas: angular-amplitude-midpoint, two-range-gradient-price, saturated-local-moments
tests: Both signed source laws at 64 and 128. Value-only stencils for gradients, source energy and fit checks, disjoint streams, reverse residual, leave-one contrasts and independent variance reconstruction.
experiments: Q-06
experiment_log: X-heg-share33
added: 2026-12-31, Codex
---

[Procedure and results](https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/share.md) for X-heg-share33. Run share33.py carry on the original ordinary Carry 2 paths and share33.py local on guided Local 0. This reuses the fitted fields in fit64G.json, fit64C.json, fit128G.json and fit128C.json. Run reduce and [midpoint.py](https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/midpoint.py) to verify archived numbers without the banks. Keep sources separate.

This is a same-parent transfer of fixed amplitude parameters. The implementation verifies the common feature layout and evaluates both gradients in one sweep. The signed translation estimator applies because the difference of log amplitudes is independent of translation. It cannot price a nodal change. No independent new chains were added. Adjust the extensive offset if feature conventions change.
