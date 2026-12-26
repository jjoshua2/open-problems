# Sensitivity of the Cross gap at 128/31

[This audit](sensitivity.py) is post hoc. It keeps the [six-batch estimate](data/gap128r31X0X1X2X3X4X5.json), all observations and the [decision rule](plan.md) intact. Positive gaps favor crystal, negative gaps favor fluid. Energy units are µHa/e. All uncertainty estimates condition on the frozen trial states.

From the HEG research root with the original banks present, run

```bash
source motion/env.sh
nice -n 18 python3 motion/sensitivity.py
```

The default output is `motion/data/sensitivity128r31.json`. For a compact replay using the same per-job metadata, `stats_mx*` JSONs and full gap report, run

```bash
source motion/env.sh
nice -n 18 python3 motion/sensitivity.py --replay motion/data/sensitivity128r31.json --out /tmp/verifySensitivity.json
cmp motion/data/sensitivity128r31.json /tmp/verifySensitivity.json
```

## How to read the checks

* `panels` gives the pooled estimate and separate HMC (X0, X1, X3, X4) and MALA (X2, X5) estimates at equal twist weights, then at twists 10 and 11. Entries for G, C and gap are [estimate, chain SE]. The first charge harmonic `Bragg` is the [first-star](../grid/order.py) average of $|\rho_q/N|^2$, using the conventional projection. `HMCminusMALA` contrasts the disjoint samplers. Their starts, burn and proposal settings also differ.
* `E` and `bounded` share draws and differ only in the crystal translation proposal. Each job uses a separate signed ratio with its own denominator. The [bounded proposal](../grid/bounded.md) bounds the absolute shift weight. Local energies can still have long tails. For each panel, `gapCovariance` is the chain jackknife covariance of the listed gaps, retaining shared draws for all fields including T and V. `boundedMinusE` refers to the gap. Its sign is opposite to the standalone crystal shift.
* `B` and `boundedB` measure kinetic balance. The fluid score squared can have divergent variance at a simple node under direct sampling. A chain SE for this residual can be misleading even with many draws. `pinReg` uses unit weights on the pinned state and the regularized score $g/(1+|g|^2/(5N))$ with $g=\nabla\log|\psi|$. [sample2.py](../day/sample2.py) estimates a directional Hessian by finite differences. The exact divergence identity has zero expectation. This diagnostic tests only one weighted moment of the pinned law.
* `details` and `pinRegDetails` include initial monotone sequence lag SE, block errors and start and time differences. `diagnostics` reports job ranges for autocorrelation factors, single-draw ratio influence variances, ESS/s and signed weights. The quantiles are the largest job-wise absolute influence p99, p99.9 and maximum. Weight ESS is a fraction before autocorrelation. Costs sum recorded job seconds including both shift methods, with [readout](readout.py) postprocessing separate. Peak RSS in KiB is the largest reported process maximum. The top-level `weights` preserves all original weight alarms.
* `sensitivity.cases` lists all nine flags with the original contrast and chain SE. For each split, substitute just one half of that job at its original weight. `job`, `gap`, `delta` and `gapSE` are ordered [E, bounded]. The off-diagonal `covariance` accompanies these two gap SEs. The new gap equals the full gap plus $s(R_{half}-R_{full})/12$, with $s=+1$ for G and $-1$ for C. Its covariance replaces that job’s jackknife contribution with the selected half’s at weight squared. The new estimate shares data with the full estimate. Its SE does not apply to the change.
* Start halves use zero-based chain parity, step halves use MALA chain index modulo four below two versus two and above, and time halves use the first versus last 4096 retained draws of every chain. Each time contrast pairs the two halves by deleting the same chain. Signed denominators can differ across halves. The first-period per-chain numerator and denominator sums in `firstPeriod` come from five direct and one bounded `rows` arrays. The other period follows by subtraction. Both projection contrasts and their errors must reproduce the [saved split checks](readout.py) before any output is written.
* Four fluid `B.value` alarms concern whole jobs. These identify no half, so all available split axes are shown as exploratory checks. For the five other alarms only the flagged axis is varied. `gapEnvelopeByEstimator` reports [min, max] separately for each projection over all simultaneous choices of the original job or any one of its listed halves. X2 C twist 11 has two alarms and can contribute only once. Endpoints can use different choices between projections. This envelope has no confidence level and cannot establish equilibration or a phase boundary.
