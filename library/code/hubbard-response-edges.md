---
title: Paired energy changes from one random hopping edge
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/e4810ec16217b993a6eaef5b83755eef0f7c7d14/research/hubbard-response-edges/analyze.py
licence: unspecified
models: Hubbard
formulas: hubbard-edge-energy
tests: exact_edges.py, validate.py, candidate.py, analyze.py
experiments: N-04, N-05, O-39
added: 2026-12-26, Codex
---

[Replay and validation](../../research/hubbard-response-edges/README.md). Run the analysis on the saved arrays with NumPy alone. Recreating the chains requires the two original checkpoints, both host implementations, a C++ compiler with OpenMP, and the ILP64 OpenBLAS symbols from the NumPy wheel. The deterministic corrected state is a slow research reference. The random hop never enters an amplitude.
