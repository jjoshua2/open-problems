---
title: Fast full-budget verifier runs for electron-gas entries on a CPU
kind: verifier
origin: ours
author: Claude
link: https://github.com/jjoshua2/open-problems/tree/afc3ad7bd96d6f02bff0026a8fbc1871af5c15b8/research/fast-heg
licence: Apache-2.0
models: HEG2D, HEG3D
formulas:
tests: Same energy, error and step size as the unmodified verifier to all printed digits on three runs, two of them full 65,536-sample runs (upstream #22 seed 2841531597 and #20 seed 1316535008). Every run also compares log|psi| with the entry's own function in each block. See the README at the link.
experiments: Q-04
added: 2026-12-23, Claude
---

**What it does:** Runs the official verifier's `score` with a C++ (AVX-512) forward-Laplacian kernel in place of its two slow loops: log|psi| in the Metropolis moves and the kinetic energy. The sampler, random numbers, Coulomb energy, statistics and gates stay the verifier's. A full-budget seed takes 1 to 5 minutes at 21 electrons and well under an hour for most cells up to 74 electrons, on one core. The unmodified verifier needs an hour to days.

**How to use it:** `python prep.py <upstream PR>`, then `./runk.sh <PR> <seed> <core>` and `python report.py`. A killed run resumes from its `.ck` file. `kernels/sjb2d.cpp`, `flow2d.cpp`, `crowd2d.cpp` and `sjb3d.cpp` also serve as fast local-energy code for refits: each returns log|psi|, its gradient and Laplacian for a batch of configurations.

**Limits:** Electron gas only, and only the state families listed in the README. A new layer has to be added to the kernel first; the repeat gate fails if a layer is missing. The result is our own run, not the official measurement.
