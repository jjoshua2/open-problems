# Radius 33 research handoff, January 1

[Three matched batches](../matched33/README.md) · [Longer controls](../long33/README.md) · [Density refit](../response33/README.md) · [Triangle correction](../shape33/README.md) · [New guide](../pulse33/README.md) · [Transfer to 64](../map64/README.md) · [Twist 11 follow-up](README.md)

## Readout

The **crystal is lower on both finite cells** with the new density correlations. The margin shrinks strongly with size. The two twists at 64 are symmetry-related. At 128 the gap concentrates on twist 11. No extrapolation to bulk melting follows. These are fully polarized variational trial energies on triangular research tori. The study does not compare spin sectors or produce a QMBL submission.

| N | Frozen comparison | G fluid | C crystal | G minus C, µHa/e |
|---|---|---:|---:|---:|
| 128 | Shared, three matched batches | −29221.014 ± .182 | −29221.039 ± .136 | +.025 ± .228 |
| 128 | Shared, longer chains | −29220.948 ± .118 | −29221.186 ± .107 | +.238 ± .160 |
| 128 | Density response | −29220.868 ± .127 | −29221.547 ± .116 | +.679 ± .171 |
| 128 | Shape, both guides | −29221.052 ± .091 | −29221.487 ± .103 | +.435 ± .138 |
| 64 | Mapped shape | −29232.124 ± .139 | −29234.133 ± .151 | +2.009 ± .205 |
| 64 | Local shape refit | −29232.168 ± .145 | −29234.171 ± .140 | +2.003 ± .201 |

Each entry uses direct signed energy estimates, equal final twist weights and chain errors. The Shape row weights the two 128 guides equally since their retained counts match. The additional C11-only audit stays separate. The larger chain or maximum common-block gap error is .138 at 128 and .215 at 64 for the local refit. Keep the paired gains and their errors separate from the absolute energies. The successive rows use different trajectories.

**What transfers.** Take the non-Bragg part of the fitted three-density kernel indexed by sorted radial bins, with the same $1/(12N^2)$ ordered normalization and target projection. This recovered 68% of the 64 fluid increment and 77% of the crystal increment. Refitting at 64 saves about .04 µHa/e more in each phase. The extra shape correlations lowered both trial energies at 128 by about .15 µHa/e in the raw paired estimate. They did little to the paired gap.

**Kinetic balance.** The isolated −52.10 ± 14.73 historical B time shift did not persist. In the final fresh twist 11 audit B time was −5.08 ± 6.47, 512-block SE 6.91. The prespecified price-gain trend missed. Raw gains were larger early in all five Shape crystal runs at twist 11. Their exploratory mean difference misses three block errors. Further checks should keep the early samples and include independent starts and a matched twist 10 control.

## Check all seven studies

The archive contains 58 production cards and 3,735,552 retained observations. [overview.py](overview.py) independently recomputes the means and delete-one-chain errors from each signed numerator and denominator with Python standard library arithmetic. It verifies the combined 128 result, distinct production chain IDs, random seed labels and bank digests across the studies. [overview.json](overview.json) records hashes, counts, model hashes, seeds and direct reductions. Compact replay reads no coordinates. For new physical measurements follow the current dedicated research-index instructions, reserve first, and use the individual study replay links.

From research/heg-periodic-fields in a clean export, with Python and NumPy, run

```bash
nice -n 19 taskset -c 16 bash quarter33/check_all.sh
```

## Next measurements

1. Use [Shape](../shape33/replay.md) and the [quarter protocol](replay.md) with new independent seeds. Run G10, G11, C10, C11, eight mixed-start chains each, 8192 discarded, 12288 retained, tripled guide and 11 leaps. Four batches give 1572864 measurements. At about 45 minutes per cell, reserve 12–14 h wall on four physical CPUs, 4 GB RAM, no GPU. Require the fresh equal-twist gap to exceed three chain and maximum block errors. Preserve all signs and start and half contrasts. Prespecify the raw divergence test before opening results.
2. For a focused kinetic test, randomize the C10 and C11 burn duration between 8192 and 16384. Hold everything else fixed including production length. Evaluate time and start interactions on new runs only. Use the numerical checks in [axis_check.py](axis_check.py) and [weak.py](weak.py) on the resulting archives.
3. For energy, fit the residual gradient force after applying the donor rather than selecting from old energy estimates. Freeze on dedicated training chains and test independently against the target-refit baseline. A [single matched 64 batch](../map64/replay.md) costs about 40 minutes. Extension to a new size or density is a new prediction and needs separate calibration and scoring data.

The final [negative controls](test_overview.py) use copies in memory to check that duplicate cards, reused seed labels, altered paired prices, altered gains and changes in chain dispersion at unchanged energy are caught. They do not modify archived observations.
