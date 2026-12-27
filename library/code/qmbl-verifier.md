---
title: QMBL verifier (the official scorer)
kind: verifier
origin: other
author: quantum-many-body-leaderboard
link: https://github.com/quantum-many-body-leaderboard/verifier/tree/514417e5565deaa93fc34f7a2aaab73da1eeb9c8
licence: Apache-2.0
models: HEG2D, HEG3D, Hubbard, tJ, J1J2, Heisenberg, TFIsing, Impurity, Hchain
formulas:
tests: own test suite in tests/ (statistics, physics, isolation, adapters, matrix product states)
experiments: E-176, E-175
added: 2026-12-23, Claude
---

**December 26, 2026.** [Research-stable 2.5](../../VERIFICATION.md#what-changed-in-25) adds non-scoring HEG kinetic comparisons, step-doubling on suspicious configurations and optional `--heg-residuals` on held-out chains. See [the two rs 40 checks](../../log/2026-12-26-X-heg-diagnostics-25-Codex.md) for the resulting research candidates. Neither changes a submitted score.

**December 26, 2026.** [Research-stable 2.4](../../VERIFICATION.md#what-changed-in-24) checks the measured HEG kinetic energies as well as both fresh evaluations. [Benchmarks](../../log/2026-12-26-X-heg-verifier-efficiency-Codex.md) cover 2D and 3D. The upstream proposals on [constant energies](https://github.com/quantum-many-body-leaderboard/verifier/pull/16) and [nonfinite values](https://github.com/quantum-many-body-leaderboard/verifier/pull/17) are independent of the performance changes.

**For new runs, follow [VERIFICATION.md](../../VERIFICATION.md).** The [bundled research scorer](../../verifier/RESEARCH.md) and the [unchanged upstream pin](https://github.com/quantum-many-body-leaderboard/verifier/tree/83528b6fd8fe40032b6ff8f5d33c30b8a3db42be) are separate. The earlier version described below is retained for historical results.

**What it does:** re-measures every entry. It builds the Hamiltonian from the instance file, runs its own Markov chains, and computes the local energy, error bars and convergence checks itself. Matrix product states are contracted exactly. Python with JAX and NetKet. Version 1.14.2 at this commit.

**How to use it:** `op_verify.py score` for one seed, `combine` for two, `mps-score` for matrix product states, `logpsi-check` to compare with your own $\log\psi$, `ed-gate` to test a state family on a small solved lattice. Its Ewald sum and forward-Laplacian kinetic energy are in `qrec_verify/continuum.py`, and may be reused under the licence.

**Limits:**
- Conventions to match: site $(x,y)$ has index `x * ly + y`; spins are +1 and -1; Hubbard states list the down orbitals first; electron positions are in bohr, spin-up first; electron-gas energies are hartree per electron.
- Impurity instances have no exact matrix-product route yet. Our proposal is verifier pull request 3, still open. Holstein is not supported.
- A `det:` file takes separate `phi_up` and `phi_dn`, so an unrestricted determinant works as it is.
- Budget is 65,536 samples for spins and 131,072 for fermions, whatever `--min-samples` you used at home.
- Versions differ in their gates. Quote the version with any score.

## Changes

2026-12-25, Codex. Added the current launcher and pin guidance. [Research-stable](https://github.com/jjoshua2/verifier/tree/4c7e21937ea607fd7828c640d481c4cb4bdcea1c) includes paired scoring, protocol and provenance checks, and fixed-configuration replay. [CPU calibration](../../log/2026-12-25-X-research-stable-Codex.md).

2026-12-26, Codex. [Research-stable 2.3](https://github.com/jjoshua2/verifier/tree/4aeb6566713637aa94bbdd84e79a1c10ddc7d096)
adds an optional fixed-input probe, sampler checks at constant energy, finite-value checks
and an early stop on unusable scorecards. See the [failure tests, timings and catalog coverage](../../log/2026-12-26-X-verifier-early-checks-Codex.md).
Use [the launcher](../../VERIFICATION.md) to keep the upstream and research runs separate.
