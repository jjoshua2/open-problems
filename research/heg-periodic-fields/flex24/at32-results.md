# Fresh Wide on the 128/32 Refit states

**The fully polarized fluid is lower by .483 ± .131 µHa/e on the combined draws.** Both twists and all three dynamics favor it after averaging the two repeats. The first three panels alone fall short of the three-error criterion. One individual twist in that first set favors the crystal. A kinetic-tail comparison flags a real sampling concern. These estimates are conditional on the selected trial families and numerical protocol.

[Decision before sampling](at32.md) · [First triplet](data/rs32Pool012.json) · [Second](data/rs32Pool345.json) · [Combined](data/rs32Pool012345.json) · [Derivative evaluator](at32.py) · [Checks on both densities](data/verified.json)

## Equal-twist local energies

The two independently trained angular factors from 128/31 are fixed. Each attaches to its own Refit parent at 32 with the same centering as at 31. All rows are µHa/e. Each HMC, guide or MALA aggregate includes two panels. Each panel has two phases and two twists with 12 chains of 4,096 retained observations per job. A pooled row is an arithmetic mean of independent estimates. Equal weight per twist, repetition and sampler was specified beforehand. Uncertainty is one chain jackknife SE conditional on these trials. Block is the largest pooled block SE on the difference.

| Set | Fluid | Crystal | Fluid − crystal | Block |
|---|---:|---:|---:|---:|
| Direct HMC | −30064.960 ± .203 | −30064.345 ± .152 | −.615 ± .254 | .236 |
| Guided HMC | −30064.707 ± .150 | −30064.325 ± .145 | −.383 ± .208 | .207 |
| Langevin | −30064.943 ± .157 | −30064.492 ± .147 | −.450 ± .216 | .205 |
| First three | −30064.832 ± .136 | −30064.401 ± .114 | −.431 ± .178 | .167 |
| Next three | −30064.908 ± .144 | −30064.373 ± .128 | −.534 ± .193 | .184 |
| All six | −30064.870 ± .099 | −30064.387 ± .086 | **−.483 ± .131** | .124 |

The twist gaps are −.627 ± .187 at 10 and −.338 ± .183 at 11. The single reversal is the first guided panel at 11 (+.225 ± .383). The [earlier R predictions](grid.md) on different paths at 128/32 were −.657 ± .171 and −.490 ± .185, equally averaged −.573 ± .126. The difference of the two pooled estimates is +.090 ± .182. The separate R estimate at 64/32 has the opposite sign, +.780 ± .165.

The observed kinetic terms are 2186.02 ± .62 (G) and 2252.24 ± .68 (C). Replacing the new local kinetic terms with the integrated gradient price gives totals −30064.856 ± .105 and −30064.441 ± .096. The paired residuals between formulas are −.014 ± .055 and +.054 ± .056. The corresponding **paired savings** using ordinary local energies are 6.326 ± .068 and 3.839 ± .066 over Refit, or 2.554 ± .057 and 1.521 ± .059 over Full. The latter uses a price evaluation of Full on these same paths. Each individual job's gain over Full exceeds five chain and block errors.

## Diagnostics

* All 24 jobs pass the signed checks. The smallest sign and weight ESS fraction are .989 and .594. The largest relative weight is 72.49 or less. The integrated correlation factors of the energy are 1.54–3.10, with 25.7–68.5 effective samples per wall second. Influence variance ranges from 1,467 to 2,335 (µHa/e)². At least .605 of the saved charge steps change per chain. The longest hold is 18. The whole comparison uses 1,179,648 observations, 14,068 seconds of job time and at most 272,852 KiB per job.
* **Seven flagged jobs.** G210 has B, price-gain time and price-identity warnings. G311 has a B time split. G510 flags B. G511 has a −1.522 ± .504 start difference in E. C110 flags the Bragg start. C311 flags the price-gain time split. C511 flags differences between the two Langevin step sizes in both gain and the price identity. See [all stored warnings](data/rs32Pool012345.json) and [the kinetic follow-up](fresh-diagnostics.md). None were dropped.
* [Independent reduction](finalcheck.py) reads the saved chain sums. It checks 48 jobs spanning both densities, fit hashes, seed arithmetic, hashes of every listed source, disjoint path IDs and all ratio and contrast estimates, including each omitted chain. Its point comparisons use saved results from the signed derivative checks. It is independent of the primary pooling code. It cannot establish the equilibrium law or verify the full implementation in another codebase.

## Very large local energies

In the highest raw-variance crystal job at each density, take the single largest absolute endpoint-average energy. Reconstruct its signed translation mixture. Compute the **unnormalized** kinetic contribution by displacing one endpoint at a time, keeping the denominator fixed and retaining all signs. With the stencil centered on the actual sample, the perturbed determinant can cross many zeros. A difference of logarithms alone would lose those signs.

| Job | Raw E | Signed weight | Change on deleting that sample | Change on dropping its chain |
|---|---:|---:|---:|---:|
| [31 C411](data/extreme31_012345.json) | −19,050,294 | 9.40 × 10⁻¹⁵ | +2.66 × 10⁻¹⁰ | −.0149 |
| [32 C010](data/extreme32_012345.json) | +763,219 | 1.20 × 10⁻¹⁴ | −5.75 × 10⁻¹² | −.0411 |

The [signed fourth-order stencil](extreme.py) at .001 and .0005 in scaled coordinates changes sign at 509 and 507 displacements for one endpoint at 31, and 250 and 164 at 32. Its weighted kinetic discrepancies from the analytic values are below 3 × 10⁻¹³ µHa/e at 31 and 5 × 10⁻¹⁵ at 32. This addresses these two events. The large-weight tail remains a separate diagnostic. All samples remain in the estimates.
