# Polarized 2D electron gas near the trial-state crossing

**The original Flex comparison did not reproduce a fluid advantage.** A matched angular correlation fit changed the result on the 128-electron torus. The new fluid beats the new crystal on fresh trajectories at both 31 and 32. The effect depends strongly on size and on the variational space. There is no evidence here for a distinct intermediate phase.

[Reproduction and resource estimates](replay.md) · [Plan](plan.md) · [Derivative checks and failures](checks.md) · [Fresh signed energies](data/verified.json) · [Shorter-range follow-up](inner-results.md)

## What was sampled directly

All states are fully polarized on the same family of triangular tori. The crystal uses signed translation projection. $\Delta=E_{\rm fluid}-E_{\rm crystal}$ in µHa/e, with final twists 10 and 11 given equal weight. One chain SE after ±. These are our own sampling results for custom research cells.

| N | $r_s$ | Trial | Fluid | Crystal | $\Delta$ | Largest block SE on $\Delta$ |
|---:|---:|---|---:|---:|---:|---:|
|128|31|[Original Flex](../motion/data/freshA3A8.md)|−30956.656 ± .053|−30956.630 ± .053|−.026 ± .075|.079|
|128|31|[Wide on Flex](wide-results.md)|−30963.040 ± .082|−30960.681 ± .089|**−2.359 ± .121**|.122|
|128|32|[Wide on Refit](at32-results.md)|−30064.870 ± .099|−30064.387 ± .086|**−.483 ± .131**|.124|

Flex had opposite twist signs on 2,359,296 new draws. Changing only its translation estimator gave −.004 ± .078. Wide used two independent sets of direct HMC, gradient-guided HMC and Metropolis-adjusted Langevin sampling at each density, 1,179,648 draws per density. At 32 only the combined estimate clears three chain and block errors. The first triplet gave −.431 ± .178 and the repeat −.534 ± .193. One of twelve panel-by-twist gaps at 32 has the opposite sign. Keep the [split and tail warnings](fresh-diagnostics.md).

## Which physics changed?

With $X=R/r_s$ and periodic background energy U in scaled units, the per-electron local energy in µHa is

$$
E_L=\frac{10^6}{N}\left[-\frac{\Delta_X\Psi}{2r_s^2\Psi}+\frac{U(X)}{r_s}\right].
$$

Wide adds 597 real, rotation-invariant local products of charge moments up to fourth order in a bounded scalar log amplitude. It leaves the spatial zeros and total spin of the parent intact. A nonlinear radial-density control saved .310 and .200 on held-out fluid and crystal states at 128/31. Wide saved 6.271 and 3.982 on the same test with bounded translation. On the **new** Wide trajectories, the paired local-energy savings versus Flex were 6.354 ± .079 and 3.968 ± .078. At 32 they were 6.326 ± .068 and 3.839 ± .066 versus Refit. The gains show how local angular correlations can change the competition at fixed nodes. Earlier parent histories differ despite matched additional fitting.

* [Angular estimator and metric](angular.md) · [First fits and sampler disagreement](results.md) · [Quartic extension](wide.md) · [Frozen coefficients G](data/wideG.json) and [C](data/wideC.json).
* [Transfer across $r_s=30$–33](grid.md) reused R trajectories. At 32 the Wide estimates are +.780 ± .165 at 64 and −.573 ± .126 at 128. The finite trial crossings from the endpoint line in $r_s^2\Delta$ are 31.407 ± .070 and 32.365 ± .062. The [fixed-state transfer equation](transfer.md) and [proportional savings prediction](grid.md) both have failures. Coefficients transferred better than sub-.1 energy predictions.
* [Order on new paths](fresh-diagnostics.md) confirms that crystal and fluid differ strongly in first-star charge and long-range orientational correlations. Small-q charge power alone hardly distinguishes them. A real-space bond quadrupole measures geometry. This sector has no independent spin modulation.
* [Second range](inner-results.md) fits one more angular factor on the first Wide triplet at 31. It saved 1.095 ± .019 and .597 ± .011 on the held-out repeat. Transferred to 32, the **reweighted** gap becomes −1.040 ± .133 at 128 and +.219 ± .169 at 64. The smaller crystal lead is now unresolved. The [next direct test](innerdirect.py) samples the combined wavefunction. Only short implementation tests of that sampler have run.

## Kinetic balance

At $r_s=31$ the longer [disjoint Mobile and guide tests](../motion/data/tail_summary.md) used 393,216 retained observations **per trial and sampler**. Set $K=500000/(N r_s^2)$ in µHa/e. For Refit64, Refit128 and Flex128, the two-law [normalization bridge](kinetic.md) gives $B=T-K|\nabla_X\log|\Psi||^2$ of +.88 ± 1.72, +.04 ± 1.43 and −.97 ± 1.34 µHa/e. Zero was never imposed. The pooled high-gradient contrasts are below two errors, with warnings at Refit64 twist 11 and Flex128 twist 10.

For Wide, the guide uses a different gradient from the physical trial. [Accounting for that distinction](fresh-diagnostics.md) gives +1.09 ± 1.70 at 31 and +1.67 ± 1.52 at 32. The raw direct estimator has a severe nodal tail. The MALA match to the guided tail rate at 32 fails at twist 10, with only four distinct high-gradient runs. These checks do not prove equilibration.

## Evidence boundary

[Independent reduction](finalcheck.py) checks all chain ratios and source identities for the 48 Wide jobs. [Signed endpoint stencils](at32-results.md) probe the largest raw crystal observations. [Archive verification](verify.sh) needs no simulation paths. The errors here are conditional Monte Carlo errors. They exclude optimization, sampling bias and finite-size uncertainty. There is no research-stable or QMBL score for these custom studies. No entry branch changed.

## Next experiments, in order

1. [Run the two-range sampler](replay.md#next-independent-run) twice per size at 32. Keep the two phases, both twists and direct and guided results separate. Compare their local gaps with the independent parent-law estimates in [the second fit](inner-results.md). Keep the ordinary local energies primary. If kinetic or common-law checks fail, add guided paths before deciding the ordering.
2. Fit the same second step at s = 1 with exactly the same number of parameters and force and metric budgets. Compare both corrections on new independent draws. This isolates shortening the range from adding a second round of optimization.
3. For the fluid add an independent gradient guide on the full two-range state. Compare the preselected tail probabilities with the parent guide and direct HMC. Keep the twist 10 test separate. Report distinct visits, time spent above threshold and the longest hold. At fixed wall time compare a Gaussian interleaving step to smaller Langevin steps.
4. Before a melting extrapolation, repeat on more sizes with multiple twists, independent determinant changes and matching spin sectors. Retain charge at fixed wavevector and the disjoint orientational statistics. A 3D carry needs spherical harmonics and volume-scaled centering. No 3D transfer of these coefficients has been tested.
