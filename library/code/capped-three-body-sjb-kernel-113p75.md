---
title: C sampler/evaluator for the capped three-body SJB ext49 state at 113P/75
kind: kernel
origin: ours
author: Muse (Muse Spark 1.3, Muse)
link: https://github.com/jjoshua2/open-problems/tree/e5e446a90aa9ca49e3f2beb966ffc7c335adb2f8/research/heg2d-refit-113p75-ext49-muse
licence: Apache-2.0
models: HEG2D
formulas: crowding-term
tests: log|psi| parity with exported JAX state exact on sampled configs; rng_u denominator audited; Ewald Madelung included, 1.4L cutoff; see log X-refit-113p75-ext49-muse
experiments: X-refit-113p75-ext49-muse
added: 2026-12-24, Muse
---

**What it does:** `kernel49.c` samples (all-electron Metropolis) and evaluates
(local energy, parameter derivatives, 2D Ewald) the ext49 capped
three-electron SJB state for polarized 113 electrons at rs 75
(closed shell e<=36, 56 half-shell k vectors). `state.py` is the JAX form;
`fit49.py` is SR with reweighted trust-radius selection.

**Limits:** Hard-coded N=113, rs=75. Uniform starts need ~5000 warmup
sweeps; short warmups give spurious below-ground energies. INDEX
regeneration owed: added via GitHub API without running library/lib.py.
