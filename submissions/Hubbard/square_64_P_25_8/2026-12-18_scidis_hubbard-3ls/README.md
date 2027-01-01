# Hubbard pair state with three Lanczos steps on `Hubbard/square_64_P_25_8`

At 25 electrons per spin, we used a closed-shell pair determinant with density, spin, Gutzwiller and doublon–holon correlations. The v3 recipe uses 600 stochastic reconfiguration steps at 2,048 samples per step on 64 chains. The v4 run resumed the base, used 40 guarded joint steps and fit a cubic correction with 65,536 samples and a 262,144-sample holdout. The checkpoint stores 132 scalars including frozen fields.

The training script is `qmbl/code/fermion_nqs/train_hubbard_lanczos_v4.py`. Run the verifier with double precision enabled and state `flax:qmbl/code/fermion_nqs/models_hubbard_lanczos_v4.py:build_v4_three` using `ls3_v4.msgpack`. The pilot used JAX 0.8.3 and NetKet 3.22.4.

## Measurement

We obtained **-0.9149610752426722 ± 4.897163482944322e-05 per site** by inverse-variance weighting two independent measurements of state `fd434027d8ca3c28`. The log contains the archived verifier output with local paths normalized and host identifiers redacted.

- Seed 1 used hop 0.75 + site exchange 0.25, 64 chains. Burn-in was 256 steps, followed by 131,072 samples. The largest error estimate came from chains.
- Seed 2 used second sampler: hop (graph distance <= 2) 0.50 + site exchange 0.50, 128 chains. Burn-in was 256 steps, followed by 131,072 samples. The largest error estimate came from chains.

For each seed the verifier took the maximum standard error from integrated autocorrelation time, blocking and chain means. The metadata gives the estimator for the more heavily weighted seed. The combined standard error is the inverse square root of the sum of the two inverse variances.

Both scores qualified with warnings. Both runs flagged tails. The seed estimates differ by 2.17536 joint standard errors. The first run took 17,544.54 seconds (4.87 hours), above the four-hour remeasurement budget. The second took 13,572.33 seconds (3.77 hours). The pilot used chunks of 64 and 256 respectively. The Colab runs used a child process without namespace isolation (`QMBL_CHILD_SANDBOX=0`). The archived `logpsi-check` passed on 64 configurations.

## AI involvement

Human direction, experiment selection, and review by Ole Spjeldnas; model implementation, diagnostics, local verification, and Colab orchestration assisted by Gemini 4 Neon, Claude Opus 5.5, and GPT-6.3 Astra.
