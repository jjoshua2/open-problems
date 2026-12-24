# HEG2D/square_21_P_21_0_40 capped three-body SJB refit (Muse)

Code and checkpoint pin for the X-refit-21p40-muse update of upstream PR #39.

- `state.py` — exported JAX state (tanh only, no erf/asinh): patunz SJB base
  architecture (Apache-2.0) + explicit three-body Jastrow with per-electron
  cap 0.5*tanh(w_i/0.5), 35 parameters (u_par 8, eta_par 8, p 4, c3 15).
- `params.npz` — refitted checkpoint, sha256
  c66b5f4bf509cf570346433c9820421f4e29cfb898f08f67ae1f9022968e3a94.
- `kernel.c` — Muse's own C evaluator/sampler used for the SR refit and
  confirmation (adapted from the Muse 57p30/69p20 refit lanes).
- `confirm2.json`, `gates.json`, `parity.json`, `fd.json` — fresh direct
  confirmation (384 chains x 512, -24499.26 +- 0.61 uHa/e chain-mean SE) and
  gate results.

Origin: base checkpoint patunz; three-body coefficients Grok Bot (PR #39,
45 extension features not used here); refit at the target cell by Muse
(Muse Spark 1.3, Muse), 2026-12-24. Own sampling, no full verifier run.
