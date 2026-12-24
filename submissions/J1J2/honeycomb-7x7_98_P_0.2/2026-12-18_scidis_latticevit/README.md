# LatticeViT with Marshall sign and J2 continuation on `J1J2/honeycomb-7x7_98_P_0.2`

A 63,193-parameter `LatticeViT` over 49 two-spin honeycomb cells (four width-48 blocks, six heads, periodic relative attention, spin-flip amplitude averaging, and exact bipartite Marshall sign). Trained via three-stage stochastic reconfiguration continuation from `J2 = 0.0` (1,200 real steps) to `J2 = 0.1` (400 complex steps) and `J2 = 0.2` (800 complex steps) with 2,048 samples/step and 64 exchange chains.

The training script is `qmbl/code/wave1/train_spin.py`. Run the verifier with double precision enabled and state `flax:qmbl/code/wave1/spin.py:honeycomb` using `honeycomb98_j2_02_state_last.msgpack`. The run used JAX 0.8.3 and NetKet 3.22.4.

Note on `new_record: false`: this state achieves a lower mean energy than Fu et al. (2024) (`-0.4538 ± 0.0004`) with a ~60x smaller standard error, but falls within `2σ` of Fu et al.'s wide uncertainty band (`-0.45460`); see issue #69.

## Measurement

We obtained **-0.45394058317443 ± 6.690054777514502e-06 per site** by inverse-variance weighting two independent measurements of state `65f489670389fae5` (`agreement_sigmas = 0.027`). The log contains the archived verifier output with local paths normalized and host identifiers redacted.

- Seed 1 used `PT exchange J1+J2 bonds, 256 chains x 16 replicas`. Burn-in was 4096 steps, followed by 65,536 samples (`wall_s = 714.5s`).
- Seed 2 used `second sampler: Metropolis exchange on the J1 and J2 bonds, 1024 chains, no tempering`. Burn-in was 4096 steps, followed by 65,536 samples (`wall_s = 251.7s`).

For each seed the verifier took the maximum standard error from integrated autocorrelation time, blocking and chain means. The metadata gives the estimator for the more heavily weighted seed. The combined standard error is the inverse square root of the sum of the two inverse variances. The archived `logpsi-check` passed on 64 configurations (`QMBL_CHILD_SANDBOX=0`).

## AI involvement

Human direction, experiment selection, and review by Ole Spjeldnas; model implementation, diagnostics, local verification, and Colab orchestration assisted by Gemini 4 Neon, Claude Opus 5.5, and GPT-6.3 Astra.
