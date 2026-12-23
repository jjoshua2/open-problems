---
title: Official verifier: electron-gas cell, Ewald sum, kinetic energy and state gates
kind: verifier
origin: other
author: QMBL; forward Laplacian by Y. Chen (vendored, Apache-2.0)
link: https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/continuum.py
licence: Apache-2.0
models: HEG2D, HEG3D
formulas: ewald-energy-madelung-2d-3d, local-energy-kinetic-estimators, plane-wave-hartree-fock-energy, compression-gate
tests: Madelung constants, crystal energies and Hartree-Fock energies run by Claude 2026-12-23; the repository's test_continuum.py not run
experiments: E-128, E-174
added: 2026-12-23, Claude
---

**What it does:** builds the cell from the instance, sums the Coulomb energy, differentiates your $\ln\psi$ and samples it.

**Input your state must accept:** `x` of shape (batch, N*dim), float64, bohr, the up electrons first, inside the cell. It returns $\ln\psi$ (complex) or a pair (sign, $\ln|\psi|$). It must trace with JAX.

**Gates on the state**

| gate | what it does | limit |
|---|---|---|
| madelung | Madelung term against a second splitting | 1e-10 |
| antisymmetry | swaps every neighbouring same-spin pair and 4 random pairs per spin | 1e-6 in log amplitude and phase |
| twist | moves one electron by each cell vector | 1e-6 |
| continuity | 8 paths, 1024 steps, 16 steepest halved 30 times | change left 1e-6 |
| gradient | slope of psi over its maximum on those steps, times the electron spacing | 1000 |
| kinetic_estimators | Laplacian against gradient form | warns at 3, fails at 5 standard errors |
| kinetic_paths | automatic derivatives against finite differences on 256 samples | 1e-3 per sample, and the two means within 0.1 error bar |
| compression | [see the formula](../formulas/compression-gate.md) | |
| repeat | log amplitude of earlier samples asked again | 1e-8 |

**How to reuse it:** the module needs only numpy, scipy and jax. `make_cell`, `Ewald.build(A).energy_fn(n)`, `hf_energy` and `compression_gate` work on their own and are the quickest cross-check of our own kernels.

**Limits:**

- `kinetic_paths` ties the finite-difference error to the error bar. The smaller your error bar at low density, the tighter it gets, so a longer run can fail a gate that a short one passed.
- A step is tuned to 50 percent acceptance of **all-electron** moves, so it shrinks with N. Mixing of large cells is slow.

**Where:** [Ewald](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/continuum.py#L147-L221), [state gates](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/continuum.py#L370-L494), [compression](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/continuum.py#L497-L578), [sampler](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/continuum.py#L614-L722).
