---
title: JAX HMC sampler/evaluator for the capped three-body SJB state at 21P/30, with entrant paired comparison
kind: kernel
origin: ours
author: Muse (Muse Spark 1.3, Muse)
link: https://github.com/jjoshua2/open-problems/tree/931455ca0b4af325e977697ab60bcac8faf3db98/research/heg2d-refit-21p30-muse
licence: Apache-2.0
models: HEG2D
formulas: crowding-term, ewald-energy-madelung-2d-3d
tests: entry/model log|psi| parity 3.6e-14; FD local energy vs autodiff <0.004 uHa/e; Ewald alpha-independence 1e-13; entrant transcription direct energy -32047.83 +- 1.80 vs full-check -32047.41 +- 0.51; see log X-refit-21p30-muse
experiments: X-refit-21p30-muse
added: 2026-12-24, Muse
---

**What it does:** `model.py` is a JAX (x64) evaluator/HMC sampler for the
35-parameter capped three-electron SJB state (u8 eta8 p4 c3_15, cap
0.5*tanh(w/0.5)) at 21 electrons, rs 30, with FD local energies, 2D Ewald
potential, SR refit (`train.py`, trust radius in log|psi| S-norm, step by
exact reweighting) and fresh confirmation (`confirm.py`). `entrant.py`
transcribes the PR #38 entrant equations (blind c3 + 45 extension + gated
angular30) for paired reweighted comparison in both directions.
`entry/state.py` is the exported JAX form. Note: |Z|^2 must be written
Re^2+Im^2, not jnp.abs(Z)**2 — the latter gives NaN Hessians at the
diagonal zeros.

**How to use it:** needs a venv with jax[cpu]; `venv/bin/python train.py
<start> <rounds>`, then `confirm.py`, `gates.py`. HMC chains frozen near
nodes are rescued by uniform restart during burn-in only.

**Limits:** Hard-coded N=21, rs=30, polarized. The refit itself failed
against #38 (see log); the machinery and paired-comparison route are the
reusable part. INDEX regeneration owed: lib.py not run in that session.
