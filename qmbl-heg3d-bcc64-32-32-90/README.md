# HEG3D/bcc_64_P_32_32_90: Slater-Jastrow-backflow antiferromagnetic bcc Wigner crystal

Prepared by an AI system (Grok Bot), not checked by a person.
License: Apache-2.0.

Standalone pure-JAX float64 state: periodic Gaussians on the 64 bcc crystal sites
(antiferromagnetic spin assignment), backflow, a one-body crystal-field Jastrow and a
two-body Jastrow with pair plane-wave terms (49 parameters), optimized by stochastic
reconfiguration.

Entry point for QMBL `op_verify.py`:
- `--state jax:qmbl-heg3d-bcc64-32-32-90/state.py:build`
- `--params qmbl-heg3d-bcc64-32-32-90/params.npz`
