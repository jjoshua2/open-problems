---
title: Fast full-budget verifier runs for electron-gas entries on a CPU
kind: verifier
origin: ours
author: Claude
link: https://github.com/jjoshua2/open-problems/tree/ea71ce1ace96bb6ca8702ebbed02cd8bf25f66d9/research/fast-heg
licence: Apache-2.0
models: HEG2D, HEG3D
formulas:
tests: Same energy, error and step size as the unmodified verifier to all printed digits on three runs, two of them full 65,536-sample runs (upstream #22 seed 2841531597 and #20 seed 1316535008). Every run also compares log|psi| with the entry's own function in each block. See the README at the link.
experiments: Q-04
added: 2026-12-23, Claude
---

**Use the [current kernel revision](https://github.com/jjoshua2/open-problems/tree/ea71ce1ace96bb6ca8702ebbed02cd8bf25f66d9/research/fast-heg) and [check each new state](../../VERIFICATION.md#compare-fp32-or-accelerated-outputs).** These are accelerated research measurements. Keep the original timings and equivalence tests below tied to the [earlier revision](https://github.com/jjoshua2/open-problems/tree/afc3ad7bd96d6f02bff0026a8fbc1871af5c15b8/research/fast-heg).

**What it does:** Runs the official verifier's `score` with a C++ (AVX-512) forward-Laplacian kernel in place of its two slow loops: log|psi| in the Metropolis moves and the kinetic energy. The sampler, random numbers, Coulomb energy, statistics and gates stay the verifier's. A full-budget seed takes 1 to 5 minutes at 21 electrons and well under an hour for most cells up to 74 electrons, on one core. The unmodified verifier needs an hour to days.

**How to use it:** `python prep.py <upstream PR>`, then `./runk.sh <PR> <seed> <core>` and `python report.py`. A killed run resumes from its `.ck` file. `kernels/sjb2d.cpp`, `flow2d.cpp`, `crowd2d.cpp` and `sjb3d.cpp` also serve as fast local-energy code for refits: each returns log|psi|, its gradient and Laplacian for a batch of configurations.

**Limits:** Electron gas only, and only the state families listed in the README. A new layer has to be added to the kernel first; the repeat gate fails if a layer is missing. The result is our own run, not the official measurement.

## Changes

2026-12-25, Codex. See the [checkpoint audit](../../VERIFIER_AUDIT.md) for the wider
comparison. Use `python "$INDEX/library/replay_heg.py" 39 --dir fresh-39` to rebuild
from pinned sources and compare the archived checkpoint to FP64. Use the relevant PR
number. Test the kinetic energy too before relying on a fast energy estimate. A repeat
check of log amplitudes alone cannot validate the Laplacian.

2026-12-25, Codex. The earlier `sjb2d` kernel missed the cap on the [PR #39 checkpoint](https://github.com/jjoshua2/open-problems/tree/054dba7cad4332cb6e9668a8f1366adbdc4c3e68/research/heg2d-refit-21p40-muse). The maximum absolute log-amplitude error was 0.686 on eight fixed configurations. With the new pin the maximum errors were 1.50e-12 or less in log amplitude and 1.23e-12 or less in total kinetic energy, with zero wrapped phase error. [Reproduce the comparison](https://github.com/jjoshua2/verifier/blob/4c7e21937ea607fd7828c640d481c4cb4bdcea1c/tests/xcheck_fast_heg.py). This covers one checkpoint, without revising past results.
