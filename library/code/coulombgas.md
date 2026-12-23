---
title: CoulombGas: normalizing-flow backflow for the electron gas
kind: wavefunction
origin: other
author: H. Xie, L. Zhang, L. Wang (fermiflow)
link: https://github.com/fermiflow/CoulombGas/tree/ca4a1eb7c4cb310d8a1a26422d8f9af7809e0d90
licence: Apache-2.0
models: HEG2D
formulas:
tests: own tests in tests/
experiments: E-096
added: 2026-12-23, Claude
---

**What it does:** finite-temperature variational Monte Carlo for the electron gas. A FermiNet-like flow moves the electron coordinates before a plane-wave determinant, and the density matrix has a learned occupation of excited states. JAX. The repository includes trained models and logs.

**How to use it:** its paper supplies the published variational value to beat on the 37-electron polarised cell at $r_s=5$. The coordinate flow is close in spirit to our ODE-flow backflow (E-096), so its architecture is worth reading before extending that.

**Limits:**
- The target is a free energy at finite temperature. Its energies are not optimised ground states.
- Demo runs assume eight GPUs. Last changed in June 2023.
