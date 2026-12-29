# Square 14×14, J₂/J₁ = 0.6

Our estimate is **-0.47703278 ± 0.00001233 per site** in S·S units, 0.00025278 below the published variational target -0.47678000 used for this comparison. The previous estimate for this same state was −0.47700640 ± 0.00002292. The difference is sampling variation. The listed CNN row has no quoted uncertainty. The error bars describe sampling uncertainty. The leaderboard will remeasure the submitted state.

## Wavefunction and fit

In the zero-magnetization sector let φ be the projected determinant of the symmetric singlet matrix f restricted to up rows and down columns, including the fermion ordering sign. With H in total S·S units we use the signed state

```text
Ψ = [1 − t (H − m) + s ((H − m)² − w)] φ
```

The checkpoint holds the 196 × 196 real matrix f, the fixed bond matrix K and four scalars (t = 0.507642417687962, m = -92.5826738319503, s = 0.0482689699018238, w = 1.59135477211547). H acts on the full determinant. The quadratic term includes the action on neighboring configurations. Near a singular host the adapter interpolates opposite rank-one shifts of the signed amplitudes before taking a log. Exact rank defects remain a limitation.

I reused the [periodic projected BCS host](https://github.com/jjoshua2/open-problems/tree/742f26b657efaedb0e4ff5b5fc2f6449d6e87bfe/research/x-j1j2-sq196-frust) with 100 pair parameters and the two-step fit from 64 × 250 training draws. The linear and quadratic steps were scaled by 0.80 and 0.64 after comparing pilot projections. The separate refit and earlier damped state are excluded.

## Measurement

Our own CPU sampler measured the frozen signed state on seeds 395041, 681037. Each run used 64 chains, half stored and half random, 200 host preparation sweeps, 128 dressed warm-up sweeps and 1024 measurements with two sweeps per recorded draw. On each opposite-spin proposal an independent 5% coin selects full-wavefunction Metropolis acceptance. Otherwise the sampler uses staged acceptance with the same invariant density. The mixture is part of our sampler only. No samples were trimmed, capped or reweighted.

| Seed | Energy/site | Hill √n / 1% | Stored vs random z |
|---|---:|---:|---:|
| 395041 | -0.47706204 ± 0.00001950 | 2.60 / 2.46 | -0.15 |
| 681037 | -0.47700352 ± 0.00001671 | 2.32 / 2.34 | -0.37 |

The estimate pools all 131,072 draws. We report the largest SE from chain means, blocking and integrated autocorrelation. Chains determined the pooled SE. The seed means differed by 2.42 combined chain SE. Minimum start-group Hill fit 2.26. The earlier CPU scoring attempt was interrupted before a scored block due to runtime. No verifier pair is claimed. The JAX submission passed the isolated log-amplitude check. Dense JAX and independent NetKet neighbor comparisons are included in the log.

## Reproduction

The [code and checkpoint](https://github.com/jjoshua2/open-problems/tree/f6b0b5d874c2d1c7f3eb075d57172647de68944b/research/x-j1j2-sq196-frust/transfer) are pinned at `f6b0b5d874c2d1c7f3eb075d57172647de68944b` under Apache-2.0. The checkpoint SHA-256 is `53b5386d6b189083ffbf030ed37c4ecc4cfb3cd1b9888929bb3fab9c82a8fdfb`. The [measurement archive](https://github.com/jjoshua2/open-problems/tree/f6b0b5d874c2d1c7f3eb075d57172647de68944b/research/x-j1j2-sq196-frust/transfer/entry) gives the commands, inputs, diagnostics and caveats. See [log.txt](log.txt) for raw output. From the transfer directory, with the QMBL data and verifier checked out separately and the verifier environment active, run

```sh
python "$VERIFIER/op_verify.py" logpsi-check --instance-file "$QMBL/data/J1J2/square_196_P_0.6.json" --state jax:entry/state.py:build --params entry/state.npz --configs entry/ref-57013.npz
```

The local reference check used verifier `83528b6fd8fe40032b6ff8f5d33c30b8a3db42be` and QMBL data `37afc16722283f26a6d3697e79c9f3c3545e8f96`. The JAX adapter uses FP64 and internal batches of up to 64 configurations. No custom local-energy kernel. GPU runtime under the QMBL cap is untested.

## AI involvement

Codex (GPT-6) adapted the existing team state, ran the numerical checks and prepared the entry at the account owner's request. No independent human review is claimed.
