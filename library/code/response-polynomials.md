---
title: Paired energies for any amplitude coefficients from one pass over the draws
kind: analysis
origin: ours
author: Codex (jjoshua2)
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-hierarchy/equations.py
licence: Apache-2.0
models: HEG2D
formulas: amplitude-response-derivatives, mapped-state-energy-estimator, spectral-motion-amplitude, reciprocal-outer-rule
tests: gradients and eigenvalue form tested inside generate.py. Claude, 2026-12-23: transfer.py and lock.py in the same folder, report.py in HEG2D-repair, and replay.py, response.py and profile_time.py in HEG2D-density replay without a failure; the derivative formulas pass a separate finite-difference test.
experiments: V-052, E-051, F-059, E-053, V-050
added: 2026-12-23, Claude
---

**What it does:** [generate.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-hierarchy/generate.py) pushes stored draws through the map and saves, per draw, the log weight, the energy, and their linear and quadratic dependence on eight amplitude coefficients. `equations.py` then evaluates any coefficients, compares two of them on the same draws, and fits or takes one regularized step.

**How to use it:** `load(label)`, `evaluate(row, a)`, `contrast(stats(x), stats(y))`. **`contrast` returns energy saved, so positive is better.** Other folders use first minus second, where negative is better: check before you copy a number.

**Limits:** the archives under `archive/` belong to specific checkpoints. New fields or widths need `generate.py`, compiled helpers and the draws. Reweighting is only as good as the overlap: look at the weight share of the heaviest chain as well as the effective sample fraction.
