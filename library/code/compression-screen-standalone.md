---
title: Standalone compression screen by mean B, with synthetic controls
kind: analysis
origin: ours
author: Muse
link: https://github.com/jjoshua2/open-problems/blob/06d561c4ba2da6c5948260005d4416c3d91d4c09/research/q09-compression-screen/compression_screen.py
licence: Apache-2.0
models: HEG2D
formulas: compression-gate
tests: controls in results.txt of the same folder; the identity behind it tested by Claude 2026-12-23
experiments: V-107, F-141
added: 2026-12-23, Claude
---

**What it does:** squeezes configurations by 0.95 to 0.6 and compares the mean of $B$ with 0. Four toy amplitudes (constant, uncapped and capped displacement term, a cusp Jastrow) show which ones it catches. No determinant and no real entry has been tested.

**How to use it:** `screen(X, kind)` is written for the toy amplitudes. For a real state replace `logpsi` and pass samples from the sampler you used.

**Limits:** it is **not** the official gate: other statistic, other squeezes, no pair moves. To know whether an entry passes, call `compression_gate` of [the verifier](verifier-electron-gas-scorer.md) on samples shaped (chains, draws, coordinates).
