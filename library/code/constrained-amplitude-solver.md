---
title: One-step choice of four amplitude coefficients with a sign constraint
kind: optimizer
origin: ours
author: Codex (jjoshua2)
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-response/response.py
licence: Apache-2.0
models: HEG2D
formulas: spectral-motion-amplitude, amplitude-response-derivatives
tests: diagnostics.py in the same folder compares the zero test with the solver on every stored row. Claude, 2026-12-23: the identity behind the zero test checked on random matrices; the solver itself not rerun.
experiments: E-053, E-164
added: 2026-12-23, Claude
---

**What it does:** takes a pilot sample with [response polynomials](response-polynomials.md) and solves one small quadratic problem for $(p,q,r,s)$, keeping the motion term non-positive for every configuration. It can also answer "add nothing": that is optimal exactly when the pair gradient is non-negative and a 2 by 2 matrix is positive semidefinite. The step is shortened so the log amplitude changes by at most 0.5 (standard deviation).

**How to use it:** `solve(row)`, or `solve(row, basic=True)` for the pair and square terms only. Fit on one half of the chains and judge on the other.

**Limits:** the curvature is the kinetic part only, plus 1% ridge. The bounds (5, 0.5, 1%) are design choices. Near the boundary the "add nothing" answer flips between resamples.
