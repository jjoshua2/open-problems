# Shuriken, 384 sites

Our estimate is **-0.43919394 ± 0.00002587 per site** in S·S units, 0.00206503 below the published variational target -0.43712891 used for this comparison. The stronger historical internal estimate of −0.43913 ± 0.00004 is only 1.34 combined SE away. The older −0.43899 ± 0.00003 short run failed thermalisation. This entry targets the published variational row. The error bars describe sampling uncertainty. The leaderboard will remeasure the submitted state.

## Wavefunction and fit

In the zero-magnetization sector let φ be the projected determinant of the symmetric singlet matrix f restricted to up rows and down columns, including the fermion ordering sign. With H in total S·S units we use the signed state

```text
Ψ = [1 − t (H − m) + s ((H − m)² − w)] φ
```

The checkpoint holds the 384 × 384 real matrix f, the fixed bond matrix K and four scalars (t = 0.35997981143362, m = -167.7295, s = 0.0252371566074181, w = 1.6558). H acts on the full determinant. The quadratic term includes the action on neighboring configurations. Near a singular host the adapter interpolates opposite rank-one shifts of the signed amplitudes before taking a log. Exact rank defects remain a limitation.

I used the archived shuriken 384 pair matrix and fitted a signed polynomial on a pilot by minimizing energy plus 0.4 times the squared residual about the pilot Ritz energy. The damping factors were 0.6753842616 and 0.4263033211. The penalty was chosen after seeing heavy tails in a different polynomial. The fixed state was measured on two fresh seeds. [Fit and protocol](https://github.com/jjoshua2/open-problems/blob/f6b0b5d874c2d1c7f3eb075d57172647de68944b/research/x-j1j2-sq196-frust/transfer/extend/RESIDUAL.md). [Pair-state archive](https://github.com/jjoshua2/open-problems/tree/60ea2a5484b5bca83538671f8f8b84acee0207a2/research/lattice-energy-factor).

## Measurement

Our own CPU sampler measured the frozen signed state on seeds 902071, 902137. Each run used 16 chains, half stored and half random, 200 host preparation sweeps, 128 dressed warm-up sweeps and 256 measurements with two sweeps per recorded draw. On each opposite-spin proposal an independent 5% coin selects full-wavefunction Metropolis acceptance. Otherwise the sampler uses staged acceptance with the same invariant density. The mixture is part of our sampler only. No samples were trimmed, capped or reweighted.

| Seed | Energy/site | Hill √n / 1% | Stored vs random z |
|---|---:|---:|---:|
| 902071 | -0.43914688 ± 0.00003820 | 2.43 / 2.54 | 1.28 |
| 902137 | -0.43924099 ± 0.00003590 | 2.70 / 2.80 | -0.48 |

The estimate pools all 8,192 draws. We report the largest SE from chain means, blocking and integrated autocorrelation. Blocking determined the pooled SE. This is an exploratory estimate. The seeds differed by 1.92 chain SE. Minimum start-group Hill fit 2.25. One draw supplied 18.4% of the second seed’s squared deviations. The earlier polynomial had a fit as low as 1.12. No full verifier scoring pair was run. The JAX submission passed the isolated log-amplitude check. Dense JAX and independent NetKet neighbor comparisons are included in the log.

## Reproduction

The [code and checkpoint](https://github.com/jjoshua2/open-problems/tree/f6b0b5d874c2d1c7f3eb075d57172647de68944b/research/x-j1j2-sq196-frust/transfer) are pinned at `f6b0b5d874c2d1c7f3eb075d57172647de68944b` under Apache-2.0. The checkpoint SHA-256 is `2763725673134e54b864dff72d3744b6fff3652d82c169c037ad9bdf1e0ff573`. The [measurement archive](https://github.com/jjoshua2/open-problems/tree/f6b0b5d874c2d1c7f3eb075d57172647de68944b/research/x-j1j2-sq196-frust/transfer/extend) gives the commands, inputs, diagnostics and caveats. See [log.txt](log.txt) for raw output. From the transfer directory, with the QMBL data and verifier checked out separately and the verifier environment active, run

```sh
python "$VERIFIER/op_verify.py" logpsi-check --instance-file "$QMBL/data/Heisenberg/shuriken_384_P.json" --state jax:transferred.py:build --params checks/resid-shuriken_384-902071-weights.npz --configs checks/resid-shuriken_384-902071.npz
```

The local reference check used verifier `83528b6fd8fe40032b6ff8f5d33c30b8a3db42be` and QMBL data `37afc16722283f26a6d3697e79c9f3c3545e8f96`. The JAX adapter uses FP64 and internal batches of up to 64 configurations. No custom local-energy kernel. GPU runtime under the QMBL cap is untested.

## AI involvement

Codex (GPT-6) adapted the existing team state, ran the numerical checks and prepared the entry at the account owner's request. No independent human review is claimed.
