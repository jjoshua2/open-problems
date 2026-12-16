# Reproduction

Keep the sibling research packages intact. From this directory run

~~~bash
bash replay.sh
~~~

The tested setup uses Python 3.12, NumPy 2.3.5, SciPy 1.17.0, Numba 0.68.1, JAX and jaxlib 0.6.2 on CPU and g++. Replay verifies the recorded hashes, rebuilds local kernels, checks eight generated parameter sets and recomputes the summaries and contrasts from saved arm arrays, derivative rows and conditional sums. It verifies the stored independent derivative and pressure checks. It skips the withdrawn historical comparison. The hashes are for the committed files.

For a new trial after compiling, the following saves the registered single-source base parameters with explicit physical cutoff. Use the generated _state builder via size_checks.build_base or size_checks.build for the full corrected trial. Ordinary upstream builders assume a different support. The registered Fourier convention is documented in [METHODS.md](METHODS.md). The script expects closed shells, N at least 26, two-digit integer spacing, a square periodic cell and equal populations or full polarization. It retains the inherited finite orbital grid. Only the small cases here have been checked.

~~~bash
source env.sh
python portable.py 29 20 polarized /tmp/portable29.npz
~~~

For a complete numerical rebuild in a **disposable checkout**, run either command below. The first recomputes from stored rows and includes independent Cartesian checks, quadrature, density derivatives and contraction tests. The second also regenerates the new raw draws. Both replace outputs. Small floating point differences can change Metropolis trajectories. Compare stochastic results statistically. The locked reporting scripts reconstruct historical 37/40 fields too. **Use corrected.json only for 37/40 comparisons to a reference.**

~~~bash
bash regenerate.sh
bash regenerate.sh --sample
~~~

## Records and design

The source trials and licenses follow [the tangent study](../HEG2D-tangent/replay.md) and [the mixed study](../HEG2D-mixed/REPLAY.md). No upstream state, submission or leaderboard item is modified. Each lock describes what had already been observed. Target comparison energies at 37 and 42 were known. New chains test an algorithm without parameter fitting there. The half rule was selected after exploratory data at 37. The density forecast at 29 followed development at other sizes.

| Before-draw record | Outputs | Interpretation |
|---|---|---|
| [Size](protocol.md) | [Initial](results.json), [controls](controls.json) | Two spin-matched trials and same-draw variants |
| [One source](common.md) | [Common](common.json), [spin control](spin_control.json) | 42 repeat and failed 37 polarization |
| [Backflow](spin.md) | [Charge](charge.json), [scan](tail.json) | Spin-even projection and retrospective radial scan |
| [Half](half.md) | [Half](half.json) | Fresh trials after selection, 37/20 without a scan |
| [Shell](holdout.md) | [Held](held.json) | Independent 29/30 sources and longer 37/40 |
| [Replacement](correction.md) | [Corrected](corrected.json) | Fresh capped 37/40 and longer 29/30 |
| [Density](prediction.md) | [Forecasts](density_path.json), [targets](future.json) | Independent 29/20 and 29/40, registered on GitHub before sampling |

Seventeen batches of 24 chains by 80 rows give 32,640 correlated configurations, all 29–42 particles. Each raw NPZ stores rows, rates, seed and model SHA-256. Columns are local energy in µHa/e, potential in Ha/e, fractional positions and fractional log gradient. The eight arms use arm, chain, row, then log weight and energy. Order is base, 00, 10, 01, 11, reciprocal, 11 with radial, reciprocal with radial. The spectral changes use the same base rows. No neural training, optimization at target size, GPU or large system run. The rare-contact study reuses earlier archived rows.

## Safeguards

Alternating uniform and 0.14-compressed starts, adaptation only during warmup, opposite-spin exchanges every fourth proposal where applicable. Default 2400 warmup moves then stride 32. The long40, long29, capped and future batches use 4800 and 64. No restarts or pooling. Require movement, weight ESS fraction at least .15 and largest chain weight at most .25. ESS concerns weights only. Primary contrasts use the larger of block influence and chain jackknife errors. Independent comparisons combine errors in quadrature. Flag split rank/folded R-hat above 1.05 including the low mode, or start/time splits beyond three combined SE. Time halves may be correlated. Same-draw controls are exploratory. The ok flag in the original control tables describes overlap only.

- Initial 42/30 base R-hat 1.0517. The independent repeat passed.
- Charge-only 37/40 reciprocal and corrected reciprocal flagged on splits, maximum 3.23. The half-state 37/40 base had R-hat 1.064. The separate longer half run passed.
- 29/30 from 26 had a 3.18 SE start split on G. Its longer run passed. The density forecast used that longer run only.
- No failed arm was discarded. Treat exploratory estimates based on flagged sources with caution. Passing these screens cannot establish convergence.

Independent JAX gradients, signs and Cartesian kinetic checks on sampled points accompany the analytical sampler. Four forced compressed points exercise the nonlinear cap, with maximum absolute kinetic discrepancy below 2e−10 Ha/e. The cap replaces per-particle W by W − t + t / sqrt(1 + (t/4)²) for t = max(W − 4,0). The [compression check](../HEG2D-tangent/pressure.py) includes twice the log amplitude, map log determinant and volume term 2N log c. Eight saved starts are each compressed by 15 factors from .85 to .04. All reported stress maxima for these new states were negative. These are finite rejection screens.

The [conditional quadrature checks](contact_verify.py) compare independent gradients and finer radial grids on subsets. An initial exploratory subset check used a subset normalization for an outer weight. It was corrected to the full-sample normalization and rerun. Full-sample estimates were unaffected. The maximum relative L1 change under refinement on the checked slices was below 2.4e−7. Rare-pair overlap is checked separately from global overlap.
