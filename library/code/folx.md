---
title: folx: forward Laplacian for JAX
kind: kernel
origin: other
author: Microsoft Research
link: https://github.com/microsoft/folx
licence: MIT
models: HEG2D, HEG3D, Atom, Molecule
formulas:
tests: not looked at
experiments:
added: 2026-12-23, Claude
---

**What it does:** computes the value, gradient and Laplacian of a JAX function in one forward pass (method: arXiv 2307.08214), and uses sparsity where it can. `pip install folx`, version 0.2.31.

**How to use it:** a possible replacement for the hand-written or loop-over-directions kinetic energy in our electron-gas training code, and an independent check of it. The verifier has its own forward Laplacian, so scores don't depend on this.

**Limits:**
- No leaderboard row names folx. 50 atom and molecule rows use the same method through the authors' own code, which is not linked.
- It keeps the full Jacobian in memory, so split the batch.
- Data-dependent indexing, such as picking the nearest image or a sorted neighbour list, turns the sparsity off. Speed on our 36-parameter states is untested and may not improve.
