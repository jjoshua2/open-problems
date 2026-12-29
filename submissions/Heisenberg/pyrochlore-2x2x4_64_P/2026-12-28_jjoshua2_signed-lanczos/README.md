# Pyrochlore 2×2×4, 64 sites

Our estimate is **-0.49784599 ± 0.00002075 per site** in S·S units, 0.00544599 below the published variational target -0.49240000 used for this comparison. The prior entry in #183 reported −0.49652747 ± 0.00003680. The difference is 31.21 nominal combined SE. The older team estimate also had short warm-up. The error bars describe sampling uncertainty. The leaderboard will remeasure the submitted state.

## Wavefunction and fit

In the zero-magnetization sector let φ be the projected determinant of the symmetric singlet matrix f restricted to up rows and down columns, including the fermion ordering sign. With H in total S·S units we use the signed state

```text
Ψ = [1 − t (H − m) + s ((H − m)² − w)] φ
```

The checkpoint holds the 64 × 64 real matrix f, the fixed bond matrix K and four scalars (t = 0.338822864480673, m = -31.384978937305, s = 0.0224777544816654, w = 0.67753760194797). H acts on the full determinant. The quadratic term includes the action on neighboring configurations. Near a singular host the adapter interpolates opposite rank-one shifts of the signed amplitudes before taking a log. Exact rank defects remain a limitation.

This builds on the pair matrix behind #183. The earlier entry used a first-order dressing. I reused the archived pyro64_refit host, estimated the energy center with 32 chains and fitted the three-dimensional Lanczos span on 32 × 160 training draws using a generalized eigensolve. The signed first and second powers were then scaled by 0.86 and 0.7396. No confirmation samples entered this fit. [Pair-state archive](https://github.com/jjoshua2/open-problems/tree/60ea2a5484b5bca83538671f8f8b84acee0207a2/research/lattice-energy-factor).

## Measurement

We measured an equivalent stateless FP64 C implementation of the submitted JAX function with the unmodified local QMBL v1.14.3 scorer. The [C/JAX comparisons](https://github.com/jjoshua2/open-problems/blob/f6b0b5d874c2d1c7f3eb075d57172647de68944b/research/x-j1j2-sq196-frust/transfer/full/parity.json) include production, random and poorly conditioned states. The scorecards refer to the C binary. The JAX submission passed its own isolated log-amplitude check. Its energy has not been measured independently by QMBL.

| Sampler | Seed | Draws | Energy/site |
|---|---:|---:|---:|
| 256 chains × 16 replicas, parallel tempering | 10942251 | 65,536 | -0.49787560 ± 0.00003156 |
| 1,024 chains, bond exchange | 7040831 | 65,536 | -0.49782346 ± 0.00002753 |

The two estimates are 1.24 combined SE apart. Each error is the maximum of blocking, integrated autocorrelation and chain-mean SE. Chain means set both errors. The combination uses inverse variance. Every block passed independent local-energy and repeat checks.

**Short warm-up.** The requested 4,096 sweeps were not executed in full. With NetKet 3.22.4 the zero constructor discard count can suppress the override. Total host row counts were below what burn-in alone requires. Both measurements warned about R-hat and tails. The minimum Hill fit was 2.68. A separate 16-chain second-sampler screen with corrected burn-in on NetKet 3.23.0 (seed 75024911, 4,096 sweeps and 16,384 draws) gave -0.49792430 ± 0.00006518. It warned on chain count and tails. It contributes no weight to the estimate.

## Reproduction

The [code and checkpoint](https://github.com/jjoshua2/open-problems/tree/f6b0b5d874c2d1c7f3eb075d57172647de68944b/research/x-j1j2-sq196-frust/transfer) are pinned at `f6b0b5d874c2d1c7f3eb075d57172647de68944b` under Apache-2.0. The checkpoint SHA-256 is `e76d12f52d0cf78a56becb7985c3d1df9a73c6493f31e7c5d0457578d6ee121c`. The [measurement archive](https://github.com/jjoshua2/open-problems/tree/f6b0b5d874c2d1c7f3eb075d57172647de68944b/research/x-j1j2-sq196-frust/transfer/full) gives the commands, inputs, diagnostics and caveats. See [log.txt](log.txt) for raw output. From the transfer directory, with the QMBL data and verifier checked out separately and the verifier environment active, run

```sh
python "$VERIFIER/op_verify.py" logpsi-check --instance-file "$QMBL/data/Heisenberg/pyrochlore-2x2x4_64_P.json" --state jax:transferred.py:build --params checks/c-pyrochlore-2x2x4_64-70219-weights.npz --configs checks/c-pyrochlore-2x2x4_64-70219.npz
```

The local reference check used verifier `83528b6fd8fe40032b6ff8f5d33c30b8a3db42be` and QMBL data `37afc16722283f26a6d3697e79c9f3c3545e8f96`. The JAX adapter uses FP64 and internal batches of up to 64 configurations. No custom local-energy kernel. GPU runtime under the QMBL cap is untested.

## AI involvement

Codex (GPT-6) adapted the existing team state, ran the numerical checks and prepared the entry at the account owner's request. No independent human review is claimed.
