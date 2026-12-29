# Full guided burn on the frozen signed Lanczos states

[Preregistered protocol](PLAN.md) · [Verifier PR #4](https://github.com/jjoshua2/verifier/pull/4) · [Pyrochlore cards](64) · [Shuriken cards](96) · [Audit results](results.json)

Both independent research pairs passed the standard production and combination gates **with warnings**. The calculations use the frozen equivalent C implementation of the signed quadratic wavefunction. The isolated amplitude checks matched 267 pyrochlore and 266 shuriken configurations with zero phase discrepancies and maximum absolute log errors of 1.57×10⁻¹³ and 1.07×10⁻¹¹ respectively. See the [broader parity checks](../parity.json) and [entry sources](../../submission). QMBL measures the submitted JAX implementations independently. These results leave the submissions untouched.

## Energies per site

| State | First, PT | Second, plain | Combined ± SE | Sampler difference | Burn, both | Both scores |
|---|---:|---:|---:|---:|---:|---:|
| [Pyrochlore 64](64/summary.json) | −0.49779101 ± 0.00003132 | −0.49786093 ± 0.00002981 | **−0.49782769 ± 0.00002160** | 1.62 SE | 12.85 min | 31.66 min |
| [Shuriken 96](96/summary.json) | −0.44006924 ± 0.00001700 | −0.44008474 ± 0.00001564 | **−0.44007763 ± 0.00001151** | 0.67 SE | 27.89 min | 62.59 min |

Each score used all 65,536 draws, 4,096 guided sweeps and 16 additional ordinary sweeps. The PT sampler ran 256 ladders × 16 replicas. The plain sampler ran 1,024 chains. Each pair used the prespecified seeds and passed the 2.5 SE agreement gate. Scores include warm-up and production. Times are sums of the cards' internal clocks and exclude pair launch and packaging.

| Comparison, absolute difference in nominal combined SE | Pyrochlore 64 | Shuriken 96 |
|---|---:|---:|
| [Previous short-warm-up pair](../README.md) for this state | 0.61 | 1.04 |
| [Separate 4,096 ordinary-sweep screen](../warm.sh), 16 chains, 16,384 draws | 1.41 | 0.89 |
| Previous first-order states in [#183](https://github.com/quantum-many-body-leaderboard/open-problems/pull/183) and [#246](https://github.com/quantum-many-body-leaderboard/open-problems/pull/246) | 30.47 lower | 4.82 lower |

The combined values are slightly higher than the earlier estimates for these same states. The new data still support the improvements over the older states. Both beat the targets in the archived instance files. The older PRs also have warm-up limitations. Differences use the quadrature sum of the reported SEs, with no correction for systematic error. No earlier draw was pooled into the new pairs. The ordinary screens give an independent check on large shifts. They have limited power to detect small bias or rare modes.

## What the faster burn changed

The [algorithm and tests](https://github.com/jjoshua2/verifier/blob/3b044b2e7239319c4278ae0927da67d9186df2c3/experiments/lanczos_burn/README.md) use N exchanges under the determinant guide, a Metropolis correction against the true signed state's magnitude, then a direct full-state exchange and, for PT, a swap round. The endpoint and active-edge proposal corrections preserve the target in exact arithmetic. The number of PT swap opportunities and the finite-time dynamics change. All production moves use the ordinary samplers. No clipping, discarding of production samples, reweighting, custom starts, aborts or seed retries.

| Cell and sampler | Guided phase (s) | Entire burn (s) | Changed at physical temperature | Fewest physical changes in a chain | Dense replays |
|---|---:|---:|---:|---:|---:|
| [64 PT](64/first.diagnostics.json) | 571.70 | 658.62 | 74.60% | 2,930 | 2,957 |
| [64 plain](64/second.diagnostics.json) | 103.83 | 112.53 | 73.92% | 2,835 | 0 |
| [96 PT](96/first.diagnostics.json) | 1,274.77 | 1,383.85 | 69.93% | 2,630 | 41,457 |
| [96 plain](96/second.diagnostics.json) | 264.94 | 289.55 | 69.43% | 2,592 | 3 |

The changed fractions count accepted, nonidentity guided proposals at β = 1. Every path uses independent LU checks. Maximum raw log determinant drift among replayed paths reached 0.000141 on 64 and 0.0378 on 96. Dense replay reuses the original randomness. Final checked errors stayed below 10⁻⁸. Each sampler also compared 4,096 randomly selected complete paths against dense updates. Repeated full-target evaluations at burn boundaries agreed exactly. These checks are important on shuriken, which needed dense replay on 0.247% of PT paths.

## What the diagnostics caught

| Card | Max split R-hat | Bulk ESS | Hill √n / 1% / 0.1% | Spikes | Largest variance share | Gates warning |
|---|---:|---:|---:|---:|---:|---|
| [64 PT](64/first.json) | 1.0115 | 46,687 | 2.64 / 2.37 / 2.33 | 220 | 11.63% | R-hat, tails |
| [64 plain](64/second.json) | 1.0245 | 55,164 | 2.76 / 2.49 / 3.33 | 238 | 2.54% | R-hat, tails |
| [96 PT](96/first.json) | 1.0039 | 60,360 | 2.009 / 2.17 / 2.26 | 271 | 8.57% | tails |
| [96 plain](96/second.json) | 1.0183 | 63,589 | 2.34 / 2.29 / 2.47 | 318 | 4.77% | R-hat, tails |

The watcher uses the full prefix, a deviation threshold of 12 × 1.4826 × MAD, and √n and 1% Hill fits. The score gate takes the smaller of √n and 0.1%. Shuriken PT started with both watcher fits below 2 at 4,096 draws. The final score just cleared 2. A finite Hill fit cannot establish a variance or calibrate the uncertainty by itself. Keep the warnings with the energy. Neither run proves the absence of slow mixing or bias. The next useful control is a longer independent run to test tail stability.

Local-energy references covered 92 positions per first score and 44 per second, with maximum relative error below 5×10⁻¹⁶. Both compact controls passed every block. All 1,568 production log-amplitude repeat checks agreed exactly. All four scores passed thermalization, acceptance, ESS and mode gates. No final score tripped the verifier's unreliable-sigma flag. The sidecars keep all early alerts.

## How much faster is warm-up?

Full-state proposals per replica for an ordinary 4,096-sweep burn are 4,096 N. Guided burn uses 2 × 4,096 + 16 N including the extra ordinary sweeps. This saves **28.44×** on the count for 64 and **40.42×** for 96. These counts exclude setup, determinant algebra, full-state repeats, diagnostics and production.

The [timing probe](timing.py) uses the actual CPU state, full sampler sizes, the same initial configurations and a synchronized, warmed ordinary / guide / guide / ordinary sequence. Each interval spans eight sweeps. Retain all timings. The [repeat after scoring](timing-solo.jsonl) reproduced the initial and final spin arrays of the [shared CPU probe](timing.jsonl) for each method, seed and sampler. These timings isolate the transition kernels using in-process host callbacks. The full scores include child-process isolation and other overhead.

| Cell and sampler | Ordinary seconds/sweep | Guided seconds/sweep | Projected burn ratio including 16 extra sweeps |
|---|---:|---:|---:|
| 64 PT | 3.516 | 0.1296 | 24.53× |
| 64 plain | 0.537 | 0.0230 | 21.37× |
| 96 PT | 6.816 | 0.3193 | 19.71× |
| 96 plain | 1.467 | 0.0610 | 21.99× |

For each cell, sum the median seconds per sweep of the two samplers to get ordinary time A and guided time B. Project the ratio as 4,096 A / (4,096 B + 16 A). The repeat after scoring gives **24.1× on pyrochlore and 20.1× on shuriken**. The earlier shared run gives 23.3× and 22.0×. The projections concern burn alone. No full-duration ordinary baseline pair was run. Production still costs 18.81 and 34.70 minutes respectively. Gains depend on how expensive the state is and how often the guide moves physical chains.

## Reproduce or audit

Check out the [measurement runtime](https://github.com/jjoshua2/verifier/tree/ffc393fd7aad81eb2eac5acd3d85ed73bbc514d7) and install its requirements in an isolated environment. Work from `research/x-j1j2-sq196-frust/transfer/full` on this branch. For a read-only audit of the archived files, set `V` to the absolute verifier checkout. The audit matches the verifier source digest, inputs, planned work, checks and seeds. It recomputes both combinations from the scorecards. It does not reconstruct the raw draws.

```bash
export PYTHONPATH="$V"
python guided/audit.py > /tmp/guided-results.json
diff -u guided/results.json /tmp/guided-results.json
python guided/benchcheck.py
```

For a technical replay on x86-64 Linux with g++ and OpenMP, use a fresh checkout. The binary fingerprint can depend on the host and compiler. Check signed amplitudes after rebuilding. Keep replay output in new directories.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=9 OMP_WAIT_POLICY=PASSIVE
bash build.sh
python bench.py
bash guided/replay.sh 64 replay-64
bash guided/replay.sh 96 replay-96
python guided/timing.py > replay-timing.jsonl
```

The original [plan](PLAN.md) fixes four seeds solely for replay. Choose fresh independent seeds before any new research. Keep the older cards tied to their runtime. The later [verifier revision](https://github.com/jjoshua2/verifier/commit/3b044b2e7239319c4278ae0927da67d9186df2c3) strengthens work-count validation and separates guided timings from ordinary sampling forecasts. The earlier sidecars extrapolate ordinary work at the guide rate, so use the actual `elapsed_s` and `wall_s` values. The four guided reports also pass the stricter movement and replay checks in the later revision.
