# Four-image Jastrow pair state with generalized Lanczos steps on `Heisenberg/pyrochlore-2x2x3_48_P`

We average a Jastrow-weighted pairing determinant over two translation cosets and inversion, with global spin reversal enforced. The four-image state omits the extra mirror projection of the eight-image trial. We trained periodic and parity supercell parameters in successive stages of 120 damped stochastic reconfiguration updates with 1,536 samples per step. We then fitted bond-dependent exchanges, ran 52 joint updates on 512 paired centers per step and fitted a linear combination of the pair state, its exchange correction and their shifted Hamiltonian actions. The checkpoint stores 60,293 scalar values, including any fixed fields.

Run the [v1.14.1 verifier](https://github.com/quantum-many-body-leaderboard/verifier/tree/9e6849c0638d764c1d3d62969756640047bfc997) with double precision enabled and state `flax:qmbl/code/wave7_pyro48/model.py:build` using `four.msgpack`. We used JAX 0.8.3 and NetKet 3.22.4. The [release manifest](https://github.com/OleSpjeldnas/scidis-discoveries/blob/d26c848eb4cb4602d82f84e533480582a2601ae1/qmbl/qmbl-wave7-2026-12-21.json) lists the SHA-256 digests of the model sources and checkpoint. We used chunk sizes 1,024 and 4,096 for seeds 1 and 2, respectively. At batch 4,096 the A100 median was 10.51 µs/evaluation over five calls (ceiling 33.29 µs).

Download the [MIT archive](https://github.com/OleSpjeldnas/scidis-discoveries/releases/download/qmbl-wave7-2026-12-21/pyrochlore-2x2x3_48_P.zip) and [release](https://github.com/OleSpjeldnas/scidis-discoveries/releases/tag/qmbl-wave7-2026-12-21) for the standalone model and both score files.

## Measurement

We obtained **-0.5038641220384056 ± 1.5434674072041137e-05 per site** by inverse-variance weighting two independent measurements of state `e2f2a1de3365003a` (`agreement_sigmas = 0.582`). The log preserves the archived verifier output with local paths normalized and host identifiers redacted.

- Seed 1 used `PT exchange J1+J2 bonds, 256 chains x 16 replicas`. After 4,096 burn-in steps it retained 65,536 samples in a run of 1602.4 s. The largest error estimate came from integrated autocorrelation time.
- Seed 2 used `second sampler: Metropolis exchange on the J1 and J2 bonds, 1024 chains, no tempering`. After 4,096 burn-in steps it retained 65,536 samples in a run of 432.4 s. The largest error estimate came from chain means.

For each seed the verifier took the maximum standard error from integrated autocorrelation time, blocking and chain means. The metadata names the estimator for the more heavily weighted seed. The combined standard error is the inverse square root of the sum of the inverse variances.

This is 5.305σ below the Astrakhantsev et al. mVMC value (PRX 2021, −0.502800 ± 0.000200), combining the two errors in quadrature. QMBL will independently remeasure the state.

Both scores qualified. Both seeds flagged tails (Hill indices 2.12 and 2.34). Seed 2 also flagged split R-hat (1.0206 for log amplitude, 1.0110 for energy). The reported sampling error excludes possible bias from incomplete mixing.

A separate CPU `logpsi-check` passed on 64 configurations against direct Flax evaluations with the checkpoint arrays placed on the JAX device (`QMBL_CHILD_SANDBOX=0`).

## AI involvement

Ole Spjeldnas directed the project. Gemini 4 Neon and GPT-6.3 Astra assisted with model development, diagnostics, Colab orchestration and submission through scidis scripts and Codex CLI.
