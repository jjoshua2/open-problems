---
title: Starting values for charge shells before neural training
kind: optimizer
origin: ours
author: jjoshua2 with AI agents
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/first_edge.py
licence: Apache-2.0
models: HEG2D
formulas: finite-shell-jastrow-start, rpa-charge-jastrow-2d
tests: target shells and all four stored errors reproduced independently on 2026-12-23
experiments: V-065, E-082, F-090
added: 2026-12-23, Claude
---

**What it does:** Computes RPA charge shells for a finite closed-shell cell and subtracts what the pair function and the displacement term already supply. [first_balance.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/first_balance.py) starts the 26-electron training from them.

**How to use it:** `raw(n, r, up, u, c, k, m)` returns target, pair part and displacement part; `evaluate(...)` adds the constant or the edge rule. Run from the study folder: `source env.sh`, then `bash compile.sh` (g++, numba, JAX with x64). It imports helpers from sibling study folders, so take the whole branch, not one file.

**Limits:** Square cells, spin averages only. Check compression before training: other cheap starts collapsed.
