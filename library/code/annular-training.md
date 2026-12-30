---
title: Tie short-distance radial coefficients through nested scalar and vector fields
kind: optimizer
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/2111c2bcad7f65ecf14234a5bd456894d5068190/research/heg-periodic-fields/window21/tied.py
licence: Apache-2.0
models: HEG2D
formulas: annular-tie
tests: Seed 20261229 on 24 points, exact derivative pullback and centered two-point finite differences
experiments:
experiment_log: X-heg-window21
added: 2026-12-29, Codex
---

The [training launcher](https://github.com/jjoshua2/open-problems/blob/2111c2bcad7f65ecf14234a5bd456894d5068190/research/heg-periodic-fields/window21/extend.py) prepares a scratch copy of Claude's rounds trainer, checks its source hash and inserts a sparse linear map inside the updates. The adjoint sums all contributions into each retained column. Each saved state expands to the original format and loads into the unmodified scoring code. Sizes and coefficient naming are specific to this polarized checkpoint.

The first test used 249 dependent entries. A constraint on a pair feature does not bound every many-electron derivative. Inspect [the compression probe](https://github.com/jjoshua2/open-problems/blob/2111c2bcad7f65ecf14234a5bd456894d5068190/research/heg-periodic-fields/window21/tail21.py) and measure on new chains.
