# Bounded translation sensitivity for the R0/R1 forecast

This is a post-hoc sensitivity analysis. At 64/30 the [R1 crystal, twist 11](../grid/data/shiftmxC64r30R111.json) had conventional weight ESS fraction 0.00238 and maximum relative weight 6411. The conventional and bounded [pooled gaps](data/gap64r30R0R1.json) diverged. Preserve the [primary analysis](forecast.md) and every draw. Apply the bounded proposal to **all eight cells** and both twists. Freeze the same four laws after seeing endpoint results and before checking the middle densities. This changes the estimator of the same projected trial.

## Replay

From the HEG research root, with both endpoint sizes at 30 and 33 ready from [readout.py](readout.py), run

```bash
source motion/env.sh
nice -n 18 python3 motion/forecast_bound.py freeze
```

After the R0/R1 readouts for 31 and 32 are available, run

```bash
source motion/env.sh
nice -n 18 python3 motion/forecast_bound.py score
```

Keep the separate `forecast.py freeze` and `forecast.py score` runs. [forecast_bound.py](forecast_bound.py) writes `motion/data/forecastBoundFrozenR0R1.json` and `motion/data/forecastBoundScoreR0R1.json` exclusively. It reproduces the endpoint artifact and checks source, summary and row hashes before accessing interior cells. Use the same environment for both actions.

## Interpretation

For crystal job `KEY` read only `rows` from `work/grid/shiftKEY.npz` and `work/day/KEY.npz`. Verify matching pinned rows and the bounded seed. [bounded.py](../grid/bounded.py) stores signed weight, endpoint-averaged local energy $E$, kinetic $T$, and balance $B$ in columns 0 through 3. Form $V=E-T$ on each draw. [stats31.py](../guide31/stats31.py) recomputes signed ratios, chain deletions and influence blocks. Compare per-job bounded energy and balance with the readout, kinetic with the shift sidecar, and pooled gap and paired shift with the original gap file. Use unchanged fluid summaries. [forecast.py](forecast.py) verifies disjoint stream and path identifiers across the jobs and supplies all prediction, crossing and covariance formulas.

* `all`, `10` and `11` show bounded forecasts. `primary` repeats the conventional analysis. `crystal` gives per-job estimates in µHa/e, weights and block checks. `audit` records the original flags and pooled sensitivities.
* `boundedMinusPrimary` gives changes with paired errors for gaps, predictions and observed-minus-predicted residuals. For $D=G-C$, the shift is $C_{\rm primary}-C_{\rm bounded}$. The fluid cancels. Delete the same chain from both signed ratios, preserving each denominator, and propagate their difference through the linear rules. No paired root comparison is implied.
* A bounded absolute shift weight does not bound local kinetic energies. The original run's extreme weight also affects paired errors. Interpret agreement as a sensitivity check on shared draws.
