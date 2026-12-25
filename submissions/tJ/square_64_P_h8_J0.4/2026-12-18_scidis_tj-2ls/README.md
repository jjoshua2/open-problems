# Projected pair state with two Lanczos steps on `tJ/square_64_P_h8_J0.4`

A projected singlet pair determinant carries density and spin Jastrow factors. The wavefunction excludes double occupancy for 28 up and 28 down electrons. The reproduction schedule uses 400 stochastic reconfiguration steps with 2,048 samples each on 64 chains. We fit a quadratic in H + 41 on 32,768 samples with a 65,536-sample holdout. The checkpoint stores 96 scalars including fixed fields.

The training script is `qmbl/code/fermion_nqs/train_tj_lanczos_v2.py`. Run the verifier with double precision enabled and state `flax:qmbl/code/fermion_nqs/models_tj_lanczos_v2.py:build_two_ls` using `ls2.msgpack`. The pilot used JAX 0.8.3 and NetKet 3.22.4.

## Measurement

We obtained **-0.6633667426662222 ± 5.6002760316643924e-05 per site** by inverse-variance weighting two independent measurements of state `c986d1a20fcdca9c`. The log contains the archived verifier output with local paths normalized and host identifiers redacted.

- Seed 1 used bond exchange 0.75 + site exchange 0.25, 64 chains (t-J, no double occupancy). Burn-in was 256 steps, followed by 131,072 samples. The largest error estimate came from blocking.
- Seed 2 used second sampler: bond 0.50 + site exchange 0.50, 128 chains. Burn-in was 256 steps, followed by 131,072 samples. The largest error estimate came from blocking.

For each seed the verifier took the maximum standard error from integrated autocorrelation time, blocking and chain means. The metadata gives the estimator for the more heavily weighted seed. The combined standard error is the inverse square root of the sum of the two inverse variances.

Both scores qualified with warnings. Both runs flagged tails. The submitted state uses the ordinary quadratic fit. The Colab runs used a child process without namespace isolation (`QMBL_CHILD_SANDBOX=0`). The archived `logpsi-check` passed on 64 configurations.

## AI involvement

Human direction, experiment selection, and review by Ole Spjeldnas; model implementation, diagnostics, local verification, and Colab orchestration assisted by Gemini 4 Neon, Claude Opus 5.5, and GPT-6.3 Astra.
