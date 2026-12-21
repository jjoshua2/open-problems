# Multi-AGP + residual triplet Pfaffian extension of the AGP singlet-pairing state for HEG2D

Apache-2.0. Prepared by an AI system (Grok Bot), not checked by a person.

Extends the AGP singlet-pairing backflow + spin-resolved three-body/extension Jastrow state
(`qmbl-heg2d-agp-singlet/`, itself built on patunz's Slater-Jastrow-backflow state,
`github.com/patunz/qmbl-heg2d @ 7ea9812`, Apache-2.0) with s-wave multi-AGP channels and a
short-range triplet Pfaffian, combined as residual linear combinations so channel weights do not
saturate:

  S = d0
      + w_s[0] * T_bcs
      + w_s[1] * (T_wig - d0)
      + w_s[2] * T_bf
      + w_s[3] * (T_env - d0)
      + w_p[0] * (pf_sgn * P_short - d0)
      + w_p[1] * (pf_sgn * P_mid - d0)

`state.py:build` builds the `combined` mode of `state_s_magp_pf.py`. All added terms are strictly
C-infinity periodic; same-spin antisymmetry, spin swap, translation and periodicity are preserved.

## Checkpoint

`states/square_26_P_13_13_30/params.npz` (sha256 `ada5f0b08f297550795fad0ed44e448a5fe02b961ecabea2486db45a2c9a1da3`),
obtained by chain-split cross-validated joint stochastic reconfiguration from the AGP singlet state.
`states/square_26_P_13_13_30/configs.npz` holds 16 reference configurations.

Entry point for the verifier: `jax:state.py:build` with `--params states/square_26_P_13_13_30/params.npz`.

## Checks (packaged copy)

- op_verify.py logpsi-check on the 16 configs: max_abs_dlog_abs 9.95e-14, max_abs_dphase 0.0, pass.
- Independent NumPy parity (`parity_numpy.py`, xp=numpy path): max |d log|psi|| 1.28e-13, sign match 16/16.
