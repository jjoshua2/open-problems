# Signed Dirac spin liquid with two Lanczos steps on `J1J2/triangular_64_P_0.125`

We combined three closed-shell projected determinants with twist weights (2, −1, −1) on the 8×8 torus. The shifted Hamiltonian polynomial has two fixed float64 coefficients, −0.15 and 0.004. The reproduction run uses zero training steps after sector selection.

The training script is `qmbl/code/spin_nqs/train_dsl_lanczos_v2.py`. Run the verifier with double precision enabled and state `flax:qmbl/code/spin_nqs/models_dsl_lanczos_v2.py:build_two_ls` using `state_best.msgpack`. The pilot used JAX 0.8.3 and NetKet 3.22.4.

## Measurement

We obtained **-0.512511856662462 ± 2.3529305915605084e-05 per site** by inverse-variance weighting two independent measurements of state `e6d66f544a97d0ef`. The log contains the archived verifier output with local paths normalized and host identifiers redacted.

- Seed 1 used PT exchange J1+J2 bonds, 256 chains x 16 replicas. Burn-in was 4096 steps, followed by 65,536 samples. The largest error estimate came from chains.
- Seed 2 used second sampler: Metropolis exchange on the J1 and J2 bonds, 1024 chains, no tempering. Burn-in was 4096 steps, followed by 65,536 samples. The largest error estimate came from blocking.

For each seed the verifier took the maximum standard error from integrated autocorrelation time, blocking and chain means. The metadata gives the estimator for the more heavily weighted seed. The combined standard error is the inverse square root of the sum of the two inverse variances.

Both scores qualified with warnings. The first tail index is below two and its uncertainty is unreliable. The second run flagged R-hat and tails. The Colab runs used a child process without namespace isolation (`QMBL_CHILD_SANDBOX=0`). The archived `logpsi-check` passed on 64 configurations.

## AI involvement

Human direction, experiment selection, and review by Ole Spjeldnas; model implementation, diagnostics, local verification, and Colab orchestration assisted by Gemini 4 Neon, Claude Opus 5.5, and GPT-6.3 Astra.
