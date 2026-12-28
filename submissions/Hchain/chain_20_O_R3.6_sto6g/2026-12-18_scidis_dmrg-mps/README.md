# DMRG MPS (χ = 64) on `Hchain/chain_20_O_R3.6_sto6g`

We used block2 SZ-DMRG on the open 20-atom chain in STO-6G. The bond dimensions increased from 16 to 32 to 64, with noise-free final sweeps. The exported array has 327,680 slots including padding. The JAX evaluator restores the fermion permutation sign and rescales after every site. The reported energy is a sampled estimate in Ha/atom.

The training script is `qmbl/code/target1_hchain/run_dmrg_hchain.py`. Run the verifier with double precision enabled and state `jax:qmbl/code/target1_hchain/mps_jax.py:build` using `h20_chi64.npz`. The pilot used JAX 0.8.3 and NetKet 3.22.4.

## Measurement

We obtained **-0.4819791642785564 ± 1.134188295909452e-07 per site** by inverse-variance weighting two independent measurements of state `d265240ae97fb0d0`. The log contains the archived verifier output with local paths normalized and host identifiers redacted.

- Seed 1 used hop 0.75 + site exchange 0.25, 64 chains. Burn-in was 256 steps, followed by 131,072 samples. The largest error estimate came from chains.
- Seed 2 used second sampler: hop (graph distance <= 2) 0.50 + site exchange 0.50, 128 chains. Burn-in was 256 steps, followed by 131,072 samples. The largest error estimate came from autocorrelation.

For each seed the verifier took the maximum standard error from integrated autocorrelation time, blocking and chain means. The metadata gives the estimator for the more heavily weighted seed. The combined standard error is the inverse square root of the sum of the two inverse variances.

Both scores qualified with warnings. Both tail indices fall below two, so the error bars are unreliable. The second run also flagged R-hat. The archive had no variational incumbent. First-state priority remains open to review. The Colab runs used a child process without namespace isolation (`QMBL_CHILD_SANDBOX=0`). The archived `logpsi-check` passed on 64 configurations.

## AI involvement

Human direction, experiment selection, and review by Ole Spjeldnas; model implementation, diagnostics, local verification, and Colab orchestration assisted by Gemini 4 Neon, Claude Opus 5.5, and GPT-6.3 Astra.
