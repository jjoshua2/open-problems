---
title: LaQX: neural quantum states for lattice models
kind: wavefunction
origin: other
author: ByteDance (Y. Gu and others)
link: https://github.com/bytedance/laqx/tree/43759ac2af4460933e294f24f433a4fb53189273
licence: MIT
models: Hubbard, J1J2
formulas:
tests: none found at the top level
experiments: Q-08
added: 2026-12-23, Claude
---

**What it does:** a JAX toolkit for neural-network states on two-dimensional lattices, with convolutional backflow for fermions. Paper: arXiv 2611.04333. It holds 21 best variational Hubbard rows and is named on 2 J1-J2 ones. Most are periodic, at $U=8$ and doping 1/8, from 8x10 up to 16x32.

**How to use it:** the most direct public route to a strong 8x48 Hubbard state. The quick-start script trains a 16x4 periodic cell at $U=8$.

**Limits:**
- Built for GPUs. Our doping there is 1/12 with a longer stripe, so a new run is needed and published checkpoints, if any, won't transfer as they are.
- Pins JAX 0.5.0. Keep it in its own environment, apart from the verifier's.
