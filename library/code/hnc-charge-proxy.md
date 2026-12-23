---
title: Periodic HNC structure factor and pair function of a pair Jastrow
kind: analysis
origin: ours
author: jjoshua2 with AI agents
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/liquid.py
licence: Apache-2.0
models: HEG2D
formulas: pair-hole-interaction-estimate, ideal-shell-structure-factor
tests: grid doubling in mode_comparison.json; the prefactor of the conditional estimate checked against the exact Fourier sum on 2026-12-23
experiments: E-064, F-076
added: 2026-12-23, Claude
---

**What it does:** Solves HNC on a periodic grid for a charge Jastrow with the ideal exchange hole built in, in under a second, and prices the interaction of two pair terms through the pair hole.

**How to use it:** `solve(cell, params)` returns S on the grid and g; `conditional(cell, params, shell_change)` returns the price for the softer core and for the long-wave term. Run from the study folder: `source env.sh`, then `bash compile.sh` (g++, numba, JAX with x64). It imports helpers from sibling study folders, so take the whole branch, not one file.

**Limits:** No backflow, no spin resolution, no triplets. The printed formula in MODES.md has half the right prefactor; the code is right. Its use for spin changes failed (F-076).
