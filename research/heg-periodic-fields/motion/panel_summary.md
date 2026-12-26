# Refit panel reduction

From the HEG research root, run after the endpoint [forecast freeze](forecast.md) and completion of all eight cells in [panel.py](panel.py) and [transfer_motion.py](transfer_motion.py). Include the 128/31 source control. This [reduction](panel_summary.py) reads only saved JSON. It uses the standard library and starts no jobs.

```bash
nice -n 18 python3 motion/panel_summary.py
```

Outputs are `motion/data/panelR0R1.json` and `motion/data/panelR0R1.md`. Both use exclusive creation. For an independent replay, add `--out /tmp/replayPanel`. Use Python 3.10 or newer with assertions enabled.

* `cells` gives both sizes at 30 through 33. `all` averages R0 and R1 at equal twists. `10` and `11` show those twists separately. Estimate triples contain the value, chain SE and maximum fixed-block SE in µHa/e. `start` and `time` are pairs of estimates and chain errors. A negative gap favors the fluid.
* `Refit` is direct. `D` and `Transfer` reuse those draws with the [signed smooth-change identity](transfer_motion.md). `RefitGain` is D minus Refit, `TransferGain` is D minus Transfer and `RefitAdvantage` is Transfer minus Refit. Each paired SE comes from joint ratio deletions. `gapBoundedMinusPrimary` negates the paired crystal shift. The fluid cancels.
* `targets` excludes the 128/31 source. It reports equal cell means, ranges and positive counts by size and over all seven targets. Error propagation uses independent R jobs conditional on fixed fits, with separate pooling at each common block length. These are descriptive comparisons of a transferred increment on locally trained D trials. Shared fit uncertainty and finite-size bias remain.
* `audit` checks matching model hashes, the exact R streams and paths shared by both analyses, and disjoint chain identifiers and seeds across training and testing. The manifest digest covers sorted summary stems and SHA-256 hashes. `flags` and `directWeightFlags` retain [readout](readout.py) alarms. `allSignedWeights` additionally includes D and Transfer under both proposals. `minOverlap` covers raw amplitude reweighting. ESS fractions omit autocorrelation.
* `B` compares Laplacian and squared-score kinetic estimates. `pinReg` checks a regularized pinned identity. Large scores near a node can invalidate Gaussian errors for B. `diagnostics` gives energy influence variance, tails, lag and ESS/s extrema. `cost` sums reported seconds and takes maximum per-process RSS. Historical bank generation and model serialization outside recorded timers are excluded.
