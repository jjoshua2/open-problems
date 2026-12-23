---
title: Four- and five-electron neighbor terms
kind: kernel
origin: ours
author: ChatGPT Codex
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/shells/star.py
licence: Apache-2.0
models: HEG2D, HEG3D
formulas: neighbor-star-contractions, bounded-log-gates
tests: same contractions against explicit sums (Claude 2026-12-23); explicit enumeration and finite differences in shells/data/checks.json
experiments: V-016, V-017, V-095, E-107, F-124
added: 2026-12-23, Claude
---

**What it does:** 11 contractions per window (charge, fully signed, partly signed, five-electron) and two windows. `star_log(xp, pos, L, mu, w)` returns the log factor. C++ values and first derivatives: [shells/moments.cpp](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/shells/moments.cpp).

**How to use it:** coordinates in units of $r_s$. `mu` and `w` come from a fit on the target state. Recenter for every new size.

**Limits:** quadratic cost, no Laplacian in C++ (energies were scored by integration by parts). The index order differs from the C++ array: portable 9 and 10 are native 10 and 11. The best states now use the smooth fields in [mixed-outer-layer](mixed-outer-layer.md) instead.
