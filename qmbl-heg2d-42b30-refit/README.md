# HEG2D square_42_P_21_21_30 refit state

Patunz Slater-Jastrow-backflow base + Grok spin-resolved three-body/ext layer
inside Codex bounded periodic-field correction (PR #43 parent, code pin
0a59166), with coeff/c3/ext coefficients and a gated Codex angular
pair/dipole/quadrupole block refit by Muse Spark via kinetic-metric ridge
stochastic reconfiguration (ridge 0.3) on 2048 pooled parent configs
(32 chains, single-electron MCMC). Quadrupole-only held-out gain was ~0;
the gain is from pair/dipole + existing-span refit.

Prepared by multiple AI systems (patunz base; Grok Bot; Codex/ChatGPT
periodic-field and angular recipes; Muse Spark refit/verification),
not checked by a person. Apache-2.0.

State: `state.py:build`, checkpoint
`states/square_42_P_21_21_30/params.npz`
(keys base, coeff, c3, ext, quad_t, quad_off), reference configs alongside.
Export-safe gate: arcsinh(w) written as log(w+sqrt(w^2+1)); JAX (x64) vs
NumPy log|psi| parity 6.4e-13 on reference configs.
