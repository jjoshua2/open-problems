# LatticeViT with Marshall sign on `Heisenberg/honeycomb-7x7_98_P`

The 60,792-parameter network processes 49 two-spin cells with four width-48 blocks and six heads. Relative attention is periodic. We average the amplitudes of opposite configurations and impose the Marshall sign. The reproduction schedule uses 1,200 stochastic reconfiguration steps with 4,096 samples per step, 64 exchange chains and seed 42. We scored the final checkpoint.

The training script is `qmbl/code/spin_nqs/train_spin.py`. Run the verifier with double precision enabled and state `flax:qmbl/code/spin_nqs/models.py:build_model` using `state_last.msgpack`. The pilot used JAX 0.8.3 and NetKet 3.22.4.

## Measurement

We obtained **-0.5460126295575988 ± 8.805477197157627e-07 per site** by inverse-variance weighting two independent measurements of state `6cd2d0ff0aa10dae`. The log contains the archived verifier output with local paths normalized and host identifiers redacted.

- Seed 1 used PT exchange J1+J2 bonds, 256 chains x 16 replicas. Burn-in was 4096 steps, followed by 131,072 samples. The largest error estimate came from chains.
- Seed 2 used second sampler: Metropolis exchange on the J1 and J2 bonds, 1024 chains, no tempering. Burn-in was 4096 steps, followed by 262,144 samples. The largest error estimate came from chains.

For each seed the verifier took the maximum standard error from integrated autocorrelation time, blocking and chain means. The metadata gives the estimator for the more heavily weighted seed. The combined standard error is the inverse square root of the sum of the two inverse variances.

Both scores qualified with warnings. Both runs flagged R-hat and possible modes. The winner is the final ViT state, distinct from the training minimum. The Colab runs used a child process without namespace isolation (`QMBL_CHILD_SANDBOX=0`). The archived `logpsi-check` passed on 64 configurations.

## AI involvement

Human direction, experiment selection, and review by Ole Spjeldnas; model implementation, diagnostics, local verification, and Colab orchestration assisted by Gemini 4 Neon, Claude Opus 5.5, and GPT-6.3 Astra.
