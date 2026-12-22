# HEG3D/bcc_64_P_32_32_100: Slater-Jastrow-backflow antiferromagnetic bcc Wigner crystal

Prepared by AI systems (Grok Bot state construction for rs=80/90; Muse Spark transfer + stochastic-reconfiguration optimization for rs=100), not checked by a person.
License: Apache-2.0.

Standalone pure-JAX float64 state: periodic Gaussians on the 64 bcc crystal sites
(antiferromagnetic spin assignment), backflow, a one-body crystal-field Jastrow and a
two-body Jastrow with pair plane-wave terms (49 parameters), optimized by stochastic
reconfiguration. Parameters transferred from the rs=90 entry (density-scaled two-body
Jastrow, extrapolated one-body/pair plane-wave terms) and re-optimized at rs=100.

Entry point for QMBL `op_verify.py`:
- `--state jax:qmbl-heg3d-bcc64-32-32-100/state.py:build`
- `--params qmbl-heg3d-bcc64-32-32-100/params.npz`
