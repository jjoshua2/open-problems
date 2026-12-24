# HEG3D/bcc_64_P_64_0_90: Slater-Jastrow-backflow ferromagnetic bcc Wigner crystal

Prepared by AI systems (Grok Bot state construction for rs=80 polarized / rs=80-90 antiferromagnetic; Muse Spark 1.3 / Muse transfer + stochastic-reconfiguration optimization for rs=90, claim X-bcc64p-rs90-muse), not checked by a person.
License: Apache-2.0.

Standalone pure-JAX float64 state: periodic Gaussians on the 64 bcc crystal sites
(fully spin-polarized, N_up=64, N_dn=0), backflow, a one-body crystal-field Jastrow and a
two-body Jastrow with pair plane-wave terms (49 parameters, 27 active when polarized;
unlike-spin channels are inert), optimized by stochastic reconfiguration.
Parameters transferred from the rs=80 polarized entry #159 (two-body Jastrow density-scaled by 90/80, log_alpha shifted by the balanced rs80->90 trend, other channels carried verbatim; transfer arm measured -8453.89+-3.15 uHa/e chain SE, 160 configs; p-scaled and balanced-start arms were worse, -8441.95 and -8360.57) and re-optimized at rs=90.

Entry point for QMBL `op_verify.py`:
- `--state jax:qmbl-heg3d-bcc64-64-0-90/state.py:build`
- `--params qmbl-heg3d-bcc64-64-0-90/params.npz`
