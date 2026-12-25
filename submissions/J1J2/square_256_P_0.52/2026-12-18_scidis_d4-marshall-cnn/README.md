# D4-equivariant Marshall-sign CNN on `J1J2/square_256_P_0.52`

A 1,380-parameter translation- and D4-equivariant 4-layer residual CNN (width 12, zero-bias odd hidden fields contracted with local spin for exact spin-flip invariance) with exact bipartite Marshall sign on the periodic 16x16 square lattice (`N = 256`). Trained with 1,600 stochastic reconfiguration steps (`2,048` samples/step, 64 exchange chains).

The training script is `qmbl/code/wave1/train_spin.py`. Run the verifier with double precision enabled and state `flax:qmbl/code/wave1/spin.py:square` using `square256_j2_052_state_last.msgpack`. The run used JAX 0.8.3 and NetKet 3.22.4.

## Measurement

We obtained **-0.4858170941437794 ± 2.748057190912447e-05 per site** by inverse-variance weighting two independent measurements of state `4eb36a0977270d5c` (`agreement_sigmas = 0.734`). The log contains the archived verifier output with local paths normalized and host identifiers redacted.

- Seed 1 used `PT exchange J1+J2 bonds, 256 chains x 16 replicas`. Burn-in was 4096 steps, followed by 65,536 samples (`wall_s = 523.5s`).
- Seed 2 used `second sampler: Metropolis exchange on the J1 and J2 bonds, 1024 chains, no tempering`. Burn-in was 4096 steps, followed by 65,536 samples (`wall_s = 183.1s`).

For each seed the verifier took the maximum standard error from integrated autocorrelation time, blocking and chain means. The metadata gives the estimator for the more heavily weighted seed. The combined standard error is the inverse square root of the sum of the two inverse variances. The archived `logpsi-check` passed on 64 configurations (`QMBL_CHILD_SANDBOX=0`).

## AI involvement

Human direction, experiment selection, and review by Ole Spjeldnas; model implementation, diagnostics, local verification, and Colab orchestration assisted by Gemini 4 Neon, Claude Opus 5.5, and GPT-6.3 Astra.
