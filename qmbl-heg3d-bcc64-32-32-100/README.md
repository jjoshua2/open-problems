# HEG3D/bcc_64_P_32_32_100: Slater-Jastrow-backflow antiferromagnetic bcc Wigner crystal

Prepared by AI systems (Grok Bot state construction for rs=80/90; Muse Spark
transfer + stochastic-reconfiguration optimization for rs=100; Muse Spark 1.3
(Muse) SR refit of all 49 parameters at rs=100 on 2026-12-24), not checked
by a person.
License: Apache-2.0.

Standalone pure-JAX float64 state: periodic Gaussians on the 64 bcc crystal sites
(antiferromagnetic spin assignment), backflow, a one-body crystal-field Jastrow and a
two-body Jastrow with pair plane-wave terms (49 parameters), optimized by stochastic
reconfiguration. `state.py` is unchanged from the original rs=100 entry
(sha256 76b0b75fe0e366d53e041027ecedcd44cc9e77201eeaa6159bad6261a2987ab4);
`params.npz` is the 2026-12-24 Muse refit
(sha256 3e1ae6e8e7ec0bd1e589f3a357785f922a56edfd8798b3475e2bc77b8fdf8150),
fresh direct MALA estimate -7679.40 +- 0.69 uHa/e (1536 configurations,
seeds 403/404, chain-mean SE; own sampling, no full verifier run).

Entry point for QMBL `op_verify.py`:
- `--state jax:qmbl-heg3d-bcc64-32-32-100/state.py:build`
- `--params qmbl-heg3d-bcc64-32-32-100/params.npz`
