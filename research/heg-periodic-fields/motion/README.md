# The polarized fluid and crystal near melting

**At 128 electrons and $r_s=31$ the answer depends on how the two trial states are optimized.** The directly sampled Cross fluid beats its projected crystal by **0.483 ± 0.078 µHa/e**. With one equally budgeted new Fourier step on each historical parent the margin is **0.180 ± 0.137**. Allowing new backflow and localization changes improves both Cross states and favors the crystal by an additional **0.100 ± 0.023** relative to the fluid. The absolute Flex difference needs more precision. None of these results identifies a new phase.

[CPU replay](replay.md) · [Primary plan](plan.md) · [Extensions](extension.md) · [Budgets and failed check](budget.md) · [Kinetic balance](kinetic-results.md) · [All absolute Refit energies, diagnostics and costs](data/panelR0R1.md) · [Earlier density grid](../grid/README.md)

These are research cells, all spins up on triangular tori, with final twists 10 and 11 equally weighted. The crystal has a signed translation integral. Define $\Delta=E_{\rm fluid}-E_{\rm crystal}$ in µHa/e. With $X=R/r_s$ and $U$ the periodic Coulomb energy with background in scaled units,

$$
E_L=\frac{10^6}{N}\left[-\frac{\nabla_X^2\psi}{2r_s^2\psi}+\frac{U(X)}{r_s}\right].
$$

Every ± below is one Monte Carlo SE conditional on the trial. Job-level chain deletions recompute signed ratios. Independent jobs combine at fixed equal weights per twist and batch. Raw cards retain lag and block errors, starts, time splits, acceptance, seed, chain IDs, signed normalization and warnings. A paired gain can have a much smaller error than an absolute energy.

## Matched Fourier update across the grid

[Refit](refit.md) keeps each D determinant fixed and changes the full density basis. Equal additional budgets per phase use 184,320 observations for forces and 576 for the metric. The D parents had unequal histories. [R0 and R1](data/panelR0R1.json) use independent direct chains after fitting, 12 × 8192 per twist, phase and batch. Total 6,291,456 draws. See the [full table](data/panelR0R1.md) for conventional projection, including the failure at 64/30. The following table consistently uses the bounded proposal as a sensitivity analysis.

| N | $r_s$ | Twist 10 | Twist 11 | Equal $\Delta$ | Max block SE |
|---:|---:|---:|---:|---:|---:|
|64|30|−1.250 ± .338|−.633 ± .300|−.941 ± .226|.212|
|64|31|+1.150 ± .287|+1.724 ± .270|+1.437 ± .197|.207|
|64|32|+3.464 ± .242|+3.020 ± .238|+3.242 ± .170|.192|
|64|33|+5.454 ± .266|+5.366 ± .238|+5.410 ± .179|.176|
|128|30|−2.374 ± .204|−2.315 ± .189|−2.344 ± .143|.148|
|128|31|−.135 ± .202|−.164 ± .209|−.149 ± .145|.141|
|128|32|+1.826 ± .163|+1.911 ± .187|+1.868 ± .124|.132|
|128|33|+3.370 ± .158|+3.820 ± .179|+3.595 ± .120|.125|

**Failure at 64/30.** Conventional $\Delta=+2.622±3.678$. The [single influential row](data/outlier_mxC64r30R111.json) was crystal R1 twist 11, chain 2, step 5621. Its weight was −6035, with a nearly singular midpoint and well matched endpoints of opposite sign. The weight ESS fraction fell to .00238. The [independent Torch replay](outlier.md) reproduced it. Omitting that one row would move the pooled gap by −3.649. All rows were kept. Mixing uniform endpoint shifts into the joint proposal bounds the absolute signed integrand weight by $1/.35$ before normalization. This is the same wavefunction measured on the same physical draws, with another auxiliary random stream.

## What transfers?

For a fixed scaled wavefunction pair, $Q(r)=r^2\Delta(r)$ is affine in $r=r_s$. With reoptimization that becomes a hypothesis. The [endpoint forecasts](forecast.md) and [bounded sensitivity](forecast_bound.md) were fixed before the new interior measurements. Earlier estimates using other fits were known. The linear Q interpolation has bounded residuals −.019 ± .251, −.318 ± .222, −.044 ± .176 and +.006 ± .156 in order 64/31, 64/32, 128/31, 128/32. The [joint check](data/residualsR0R1.json) gives $\chi^2=2.28$ on four residuals. Log-density interpolation gives 3.05. Frozen endpoint tangents also fit. These correlated comparisons cannot select one law. Conventional fits involving the bad 64/30 endpoint have poor leverage.

[Bounded endpoint roots](data/forecastBoundScoreR0R1.json) under linear Q are 30.377 ± .080 and 31.051 ± .047 respectively, a shift of +.673 ± .093. These are finite trial crossings. With only two sizes, extrapolating to a thermodynamic transition would be unjustified.

**The coefficient increment failed.** The [frozen rule](transfer_motion.md) adds $\sqrt{r/31}\,B_N(w_R-w_D)_{128,31}$ to each local D. Here $B_{128}=I$ and $B_{64}$ is the precomputed coarse-mesh pseudoinverse. The full transferred step lost on all seven targets in both phases. Equal-target ordinary paired losses were .199 ± .003 in the fluid and .199 ± .018 in the crystal. Local refitting instead saved .198 ± .003 and .097 ± .014. The conventional crystal means include the anomalous 64/30 job. Signed and bounded results, source self-check and absolute numbers are separate in the [panel](data/panelR0R1.md). These mean errors condition on the common source increment.

## Moving the nodes at 128/31

[Cross](data/gap128r31X0X1X2X3X4X5.json) was frozen before 2,359,296 direct draws, including two crowded-start Langevin batches. Conventional fluid and crystal energies were −30956.606 ± .057 and −30956.123 ± .053. Twist gaps −.539 ± .112 and −.427 ± .108, disjoint half gaps −.475 ± .108 and −.491 ± .112, largest pooled block SE .080, starts −.082 ± .158, time +.019 ± .153. All six batch gaps were negative. Bounded shifts gave −.496 ± .079. The [kinetic tests](kinetic-results.md) explain why the raw direct balance was suspect. A guided repeat gave −.466 ± .159. Its crystal control had center-of-mass kinetic energy [−.031 ± .016 projected versus 3.751 ± .017 pinned](data/cmcheck.json).

[Flex](flex.md) uses X0–2 for joint motion and amplitude fitting, with a scalar-only control. [Exchange paths](data/node.json) moved on 86 of 86 well-conditioned tests across both phases. Ten other paths failed the conditioning filter. Scalar multiplication preserved the zeros. This test concerns pinned states. We used [two-sided mixtures](three.md) for new trials, matching X3 with A0 and X4 with A1. Each side contributed 12 × 1024 positions per twist per repeat. The same draws estimate the scalar gain and its covariance with the whole step.

| Paired saving over Cross | Fluid | Projected crystal |
|---|---:|---:|
| Full Flex | .224 ± .009 | .324 ± .021 |
| Scalar only | .145 ± .003 | .148 ± .004 |
| Full minus scalar saving | .079 ± .009 | .176 ± .020 |

[Direct A0 and A1](data/gap128r31A0A1.json) gave −30957.177 ± .231 and −30956.675 ± .165, gap −.502 ± .284. [Independent baselines plus the paired changes](data/flex_result.json) yield −.600 ± .195 from X5 or −.365 ± .161 from the guided baseline. They share the same gain samples. The X5 maximum block SE is .211. The two direct repeats and the signed comparisons have individual kinetic, time and start flags. The full gain beyond the scalar includes compensation and step size differences. A pure nodal effect cannot be isolated from this contrast.

## Three dimensions

Separate endpoints matter. The [14-electron submission](../starpair/README.md) is a simple cubic fixed-population state. The [earlier independent BCC54 singlet check](../day/README.md) gave −8466.874 ± .304 at 90, Gamma and zero momentum. Against the two historical trials that is a gain of 15.924 ± .619, remaining −3.925 ± .408, fraction 1.327 ± .042. For $f=(A-C)/(A-B)$ with $A$ old singlet, $B$ two-sublattice and $C$ new, propagate the joint covariance against $(1-f,f,-1)/(A-B)$, using independent trial errors here. This comparison includes unequal optimization. Releasing the old zeros and adding strong scalar correlations both mattered. The earlier BCC result was recovered from archived checks. It was not sampled again in this panel.
