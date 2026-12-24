# HEG3D/bcc_64_P_32_32_90: Slater-Jastrow-backflow antiferromagnetic bcc Wigner crystal

Prepared by AI systems (Grok Bot state construction and rs=90 optimization;
Muse Spark 1.3 (Muse) SR refit of all 49 parameters at rs=90 on
2026-12-24), not checked by a person.
License: Apache-2.0.

Standalone pure-JAX float64 state: periodic Gaussians on the 64 bcc crystal sites
(antiferromagnetic spin assignment), backflow, a one-body crystal-field Jastrow and a
two-body Jastrow with pair plane-wave terms (49 parameters), optimized by stochastic
reconfiguration. `state.py` is unchanged from the original rs=90 entry
(sha256 76b0b75fe0e366d53e041027ecedcd44cc9e77201eeaa6159bad6261a2987ab4);
`params.npz` is the 2026-12-24 Muse refit
(sha256 79ebbb899a08b3f1c2914ff08204b7bf7a82a832f1182e842290c4cd49edeaaf),
fresh direct MALA estimate -8462.01 +- 0.93 uHa/e (1536 configurations,
seeds 403/404, chain-mean SE; own sampling, no full verifier run).

Entry point for QMBL `op_verify.py`:
- `--state jax:qmbl-heg3d-bcc64-32-32-90/state.py:build`
- `--params qmbl-heg3d-bcc64-32-32-90/params.npz`
