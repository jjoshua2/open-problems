# Slater-Jastrow-DH with compiled 2-step Lanczos on `Hubbard/square_36_P_12_4`

Closed-shell Fermi-sea Slater determinant dressed with density/spin Jastrow and doublon-holon correlators, wrapped in an exact compiled 2-step Lanczos projector `(1 + α₁ H + α₂ H²)|ψ₀⟩` (708-byte parameter file). Base state trained with 600 SR steps, followed by generalized Lanczos fitting and holdout validation.

Run the verifier with double precision enabled and state `flax:qmbl/code/fermion_nqs/models_hubbard_lanczos_v3.py:build_two_ls` using `hubbard36_pair_ls2.msgpack`. The run used JAX 0.8.3 and NetKet 3.22.4.

## Measurement

We obtained **-1.1840991917305925 ± 3.250155643406499e-05 per site** by inverse-variance weighting two independent measurements of state `434708acf2b1c5d0` (`agreement_sigmas = 0.194`). The log contains the archived verifier output with local paths normalized and host identifiers redacted.

- Seed 1 used `hop 0.75 + site exchange 0.25, 64 chains`. Burn-in was 256 steps, followed by 131,072 samples (`wall_s = 293.3s`).
- Seed 2 used `second sampler: hop (graph distance <= 2) 0.50 + site exchange 0.50, 128 chains`. Burn-in was 256 steps, followed by 131,072 samples (`wall_s = 262.1s`).

For each seed the verifier took the maximum standard error from integrated autocorrelation time, blocking and chain means. The metadata gives the estimator for the more heavily weighted seed. The combined standard error is the inverse square root of the sum of the two inverse variances. The archived `logpsi-check` passed on 64 configurations (`QMBL_CHILD_SANDBOX=0`).

## AI involvement

Human direction, experiment selection, and review by Ole Spjeldnas; model implementation, diagnostics, local verification, and Colab orchestration assisted by Gemini 4 Neon, Claude Opus 5.5, and GPT-6.3 Astra.
