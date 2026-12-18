# tJ/square_64_P_h8_J0.4 — Gutzwiller-projected AGP + AF/stripe + 2-body/3-body Jastrow

Prepared by an AI system (Grok Bot), not checked by a person.

## State

A Gutzwiller-projected antisymmetrized geminal power (AGP) wavefunction in the canonical no-double-occupancy `t-J` basis (`L = 8`, `N = 64`, `N_up = N_dn = 28`, `J = 0.4`, `nn_term = true`), with:
- Translation-invariant pairing channel `f_trans` (initialized from periodic d-wave BCS) plus staggered antiferromagnetic (`f_af`) and period-8 stripe (`f_stripe`) pairing channels (192 pairing parameters).
- `C4v`-symmetric hole-hole (`v_hole`, 15 params) and spin-spin (`v_spin`, 15 params) two-body Jastrow factors.
- Four local 3-body hole-spin-spin and 4-spin plaquette Jastrow correlators (`w3_body`, 4 params).
- Total parameters: 226. Optimized with 120 steps of Stochastic Reconfiguration (SR) on 1 CPU core (7.2 min).

## Independent checks and official verifier measurements

- **Independent pure-NumPy `logpsi` parity check**: max `|logpsi_jax - logpsi_numpy| = 1.88e-13` on 16 random valid `t-J` configurations.
- **Official `op_verify.py logpsi-check`**: `max_abs_dlog_abs = 0.0`, `max_abs_dphase = 0.0`, `pass = true`.
- **Official `op_verify.py score`** (`qrec_verify v1.11`, `--min-samples 4096`, submitted kernel cross-checked against NetKet generic estimator to `<= 6.04e-13` on every block):
  - Seed `171217` (8,192 samples, 64 chains, 163.7 s): `E/site = -0.64547003 ± 0.00040111` (`qualified = true`, `e_rhat = 1.0018`, `logabs_rhat = 1.0230`, `ESS_bulk = 7778`, `IAT = 1.025`).
  - Seed `171218` (8,192 samples, 64 chains, 171.1 s): `E/site = -0.64617387 ± 0.00038056` (`qualified = true`, `max |dE| = 3.62e-13`).
- **Official `op_verify.py combine`**:
  - Combined `E/site = -0.64584044 ± 0.00027608` (16,384 total samples; seed agreement `1.27σ`).
  - Standing variational record: `-0.642660 ± 0.000080` (Sorella et al., PRL 88, 117002 (2002)).
  - Margin: `-0.003180` per site (**11.06σ** below the standing variational record; `verified = true`, `new_record = true`).
