# HEG3D/bcc_64_P_64_0_80: Slater-Jastrow-backflow ferromagnetic bcc Wigner crystal

Prepared by an AI system (Grok Bot), not checked by a person.
License: Apache-2.0.

Standalone pure-JAX float64 state: periodic Gaussians on the 64 bcc crystal sites
(fully spin-polarized, N_up = 64, N_dn = 0), backflow, a one-body crystal-field Jastrow and a
two-body Jastrow with pair plane-wave terms (49 parameters), optimized by stochastic
reconfiguration at rs = 80, starting from the rs = 80 antiferromagnetic bcc crystal parameters
of the bcc_64_P_32_32_80 entry.

Entry point for QMBL `op_verify.py`:
- `--state jax:qmbl-heg3d-bcc64-64-0-80/state.py:build`
- `--params qmbl-heg3d-bcc64-64-0-80/params.npz`

`state.py` sha256 `76b0b75fe0e366d53e041027ecedcd44cc9e77201eeaa6159bad6261a2987ab4` (identical to the bcc_64_P_32_32_80 state code); `params.npz` sha256 `127e933bbf066de9a09a2804a1a3d1e694eba863b18650aafa6225199d395a64`.
