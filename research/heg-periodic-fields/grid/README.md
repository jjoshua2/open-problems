# Polarized triangular fluids and crystals at 64 and 128

[Protocol](plan.md) · [Numerical digest](data/digest.json) · [CPU replay and handoff](handoff.md) · [Earlier work](../day/README.md)

The fully polarized plane-wave fluid beats the translation-projected polarized crystal at $r_s=30$ in both cells. The crystal wins at 32 and 33. At 31 the 64-electron cell favors the crystal. The 128-electron cell leans toward the fluid, with a smaller margin that depends on the precision test. These are comparisons of two variational families. They do not determine the thermodynamic melting point or establish an intermediate phase.

## Direct energies

µHa per electron, one chain jackknife standard error. Negative gaps favor the fluid. Each number averages final twists 10 and 11 equally, except the two twist columns. The first comparison uses independent T and U jobs for every trial. No samples used to fit the D states enter those jobs. The full estimates add V everywhere and W through Z in three selected close cells. Both T and U had the same sign at every size and density. The [raw primary table](data/directTU.json) includes energies for each twist, lag and block errors, moments, split checks and job keys.

| N | $r_s$ | Primary gap | Full fluid | Full crystal | Full gap | Gap 10 | Gap 11 | Full block SE |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|64|30|−0.99 ± .37|−31923.51 ± .08|−31922.51 ± .10|−0.99 ± .13|−1.09 ± .19|−0.90 ± .18|.14|
|64|31|+0.85 ± .26|−30968.81 ± .09|−30970.11 ± .13|+1.30 ± .16|+1.50 ± .27|+1.10 ± .17|.16|
|64|32|+2.99 ± .35|−30070.66 ± .16|−30073.50 ± .26|+2.84 ± .31|+2.59 ± .53|+3.09 ± .33|.33|
|64|33|+4.90 ± .24|−29223.61 ± .15|−29228.71 ± .16|+5.10 ± .22|+4.90 ± .29|+5.29 ± .32|.24|
|128|30|−2.31 ± .19|−31910.01 ± .12|−31907.44 ± .12|−2.56 ± .17|−2.60 ± .25|−2.52 ± .24|.19|
|128|31|−0.56 ± .18|−30956.18 ± .06|−30955.87 ± .05|−0.31 ± .08|−0.24 ± .12|−0.38 ± .11|.08|
|128|32|+1.83 ± .19|−30058.37 ± .11|−30060.25 ± .11|+1.89 ± .15|+1.81 ± .22|+1.96 ± .21|.16|
|128|33|+3.90 ± .17|−29211.97 ± .11|−29215.91 ± .09|+3.94 ± .14|+3.82 ± .21|+4.05 ± .20|.16|

At 128/31 the primary gap is −.561 with block SE .193, and the [fresh extra comparison](data/direct128r31VWXYZ.json) gives −.252 ± .093. Both fall short of three block errors. [Pooling](data/direct128r31TUVWXYZ.json) gives −.306 ± .083, over three SE. A stronger kinetic guide gives +.074 ± .221 against the same crystal. Treat the 128/31 ordering as unresolved. The fresh checks at [64/30](data/direct64r30VWXYZ.json) and [64/31](data/direct64r31VWXYZ.json) gave −.996 ± .138 and +1.397 ± .185.

## What changed

* [cap128](../day/data/cap128.json) at 30 was frozen before any new fitting. New HMC gave −31909.642 ± .175 and independent SFC64 Langevin gave −31909.863 ± .282. The [pooled value](data/frozen.json) is **−31909.722 ± .152**, consistent with the earlier −31909.474 ± .248. Both samplers use the native evaluator. An independent [PyTorch calculation](oracle.md) reconstructed real orbitals, density mesh, backflow, both gates, all gradient components, Hessian trace and the neutral Ewald potential. Maximum local energy discrepancies were below $7\times10^{-9}$ µHa/e at 128 and $9\times10^{-10}$ at 64, including cap transitions. These are point checks.
* The first Langevin warmup left two crowded starts [immobile](../day/data/gridFast10.json). That entire job is excluded. The same starts passed after a logarithmic step ramp. V uses this ramp. W through Z alternate jittered and fixed HMC. All production jobs run on CPU.
* At 64 we [transfer](initial.py) the local fluid terms with extensive offsets and use $C_N(v)=(N/128)C_{128}(128v/N)$ for the complete second gate. Use the existing 64 density coefficients. The initial gap at 30 was **+1.63 ± .78**. After fitting it reversed. The quoted initial uncertainty is descriptive since those samples entered training.
* The [matched fits](optimize.py) used three new updates on each phase at each density and size. Each used 12 chains × 1,536 draws per twist, taking every fourth draw for a common two-twist solve. Center the force within twist. Fit 95 or 882 Fourier coefficients plus local scalars and backflow, and also the crystal width. Use pinned forces, a damped kinetic metric and a Schur complement. The pinned approximation, the empirical metric at moving nodes and unequal historical training limit claims about optimality. The crystals retained their own smooth gates. Both phases had equal new sample and update budgets, with different elapsed times. The T and U averages use the actual signed translation projection. [Training path](data/trajectoryABCTU.json).

## Kinetic balance and translation weights

The ordinary gradient-square identity can miss rare events near a determinant zero. A raw positive residual with a small empirical error occurred repeatedly in fluids. The [three-displacement identity](mixture.md) found much larger negative contributions and sometimes higher variance. The [kinetic guide](umbrella.md) directly samples high gradients. All eight D checks gave residuals within two chain SE of zero. These checks do not certify that every chain has mixed globally.

At 128/31 twist 10 none of 522,240 ordinary draws reached $|g|^2>60N$. The guide reached it 42 times in 41,472 draws. Its weighted contribution to the raw residual was −5.21 ± 1.62, but the energy change on including this tail was +.0037 ± .0069. The [diagnostic](data/tailcost.json) also tests thresholds 12N, 30N and 150N. No production energies are trimmed. A zero event count gives no empirical information about the size of a missing tail.

The original crystal shift proposal had occasional very large relative weights. One 64/30 confirmation reached 4,139 times the mean. The [coupled anchor proposal](bounded.md) bounded absolute weights and reduced that relative maximum to 42. The [paired remeasurement](data/extended.json) changed the complete 64 gaps to −.976 ± .125 at 30 and +1.199 ± .122 at 31. The 64/33 primary gap changed from +4.90 to +5.18. All eight primary signs survived. The original estimates and tails remain in the digest.

## Reproducible small gains

Keep D nodes fixed. [Average the density coefficients](shrink.py) of A through D with separate multipliers for pair and cubic terms, trained only on T. Apply signed integration by parts on U and independently on V. The second estimate uses the [same frozen changes](data/smoothRepeat.json) and fresh chains.

| 128 $r_s$ | Fluid gain U | Fluid gain V | Crystal gain U | Crystal gain V |
|---:|---:|---:|---:|---:|
|30|.138 ± .011|.142 ± .012|.101 ± .010|.106 ± .014|
|31|.160 ± .009|.178 ± .010|.118 ± .009|.111 ± .010|
|32|.157 ± .008|.171 ± .013|.100 ± .007|.110 ± .011|
|33|.240 ± .017|.257 ± .018|.069 ± .007|.084 ± .011|

This reduction is consistent with fitting noise in a large mesh. At 64/30 equal averaging **cost** the fluid .082 ± .005 on U. The fitted averaging rule recovered at most a few hundredths at 64. The paired precision applies to the change only. Separate [direct Smooth runs](data/direct128r30F.json) gave a gap of −1.717 ± .238 at 128/30, with raw fluid balance and crystal start diagnostics flagged at twist 10. They favor the fluid but cannot resolve the small individual gains. No record is claimed.

## What transfers

For fixed scaled-coordinate states, $r_s^2 E=T_0+r_s V_0$ exactly. [Predicting](report.py) 31 and 32 from 30 and 33 by interpolating $r_s^2$ times the gap gave primary observed-minus-predicted residuals of −.39 ± .36 and −.20 ± .40 at 64, and −.60 ± .23 and −.26 ± .23 at 128. Interpolating the gap in log density gave −.19, −.01, −.39 and −.07 respectively. Predictors share endpoints. These data do not establish a preferred law. The [frozen tangent tests](data/digest.json) propagate energy and kinetic covariance.

Linear interpolation of $r_s^2$ times the pooled gap between adjacent opposite signs puts trial crossings near **30.42 ± .04** and **31.13 ± .03**. These errors are conditional on interpolation and sampling. The shift between sizes is much larger. [Rotation checks](data/torus.json) confirm that a 60° rotation maps the two 64 twists into each other for the full state. At 128 the free finite-cell exchange plus kinetic energy differs by 16.59 µHa/e between twists at 30. It is a calibration, with no subtraction from the interacting gaps.

At 30 the [charge Bragg intensity](data/order.json) $S(G)/N$ changes from .02382 to .01151 in the fluid and from .07742 to .06621 in the crystal. At 33 the corresponding values are .02478 to .01186 and .08362 to .07500. The charge orders remain different. The connected sixfold signal at separations 7.8–9.2 in the 128 cell has no resolved positive plateau. The [observables](order.md) include matched wavevectors in scaled units, the minimum wavevector, and disjoint-neighborhood angular correlations. Fully polarized spins supply no independent spin-order test. A broader set of sizes, inequivalent twists, competing nodes and spin sectors would be needed for a phase claim.

## Independent checks of the closest cells

The [second guide](data/closeguide.json) used $c=3N$ and 12 chains of 6,144 measurements per twist. Holding the pooled crystal estimates fixed, the three fluid-minus-crystal gaps are −1.222 ± .267 at 64/30, +1.451 ± .302 at 64/31 and +.074 ± .221 at 128/31. The respective guide residuals are −3.95 ± 4.72, −6.26 ± 3.57 and −2.01 ± 3.11. Sharing the crystal makes these comparisons correlated with the primary estimates. The guide checks for the original cap128 at [10](data/umbrellacap128t10s1.json) and [11](data/umbrellacap128t11s1.json) give an equal-weight −31909.004 ± .290 with residual −.89 ± 3.26. Keep this separate from the two ordinary samplers since its target and weighting differ.

[Bank integrity](data/integrity.json) checks 248 valid jobs at four saved positions in every chain. The replay reproduces the pinned local energies and kinetic residuals, with a maximum alternate reconstruction difference of $3.64\times 10^{-12}$ for the potential. Hashes identify the fitted JSON used during replay. Other checks can give isolated nominal three-SE flags, including the 128/31 V crystal start split. Consult each job and the pooled diagnostics. A guide test or a small energy error does not prove equilibrium.

The [quality report](data/quality.json) records all signed averaging overlap checks. The smallest fraction of signed norm retained upon deleting a chain was .893. A low weight fraction in one 64-electron crystal gives another reason for caution about the tiny changes at that size.

## Why the contrast is sensitive to density

At 128/31 the fluid saves 65.88 ± .61 in kinetic energy and gives back 65.58 in interaction energy. Their difference is small. With fixed scaled-coordinate states and $D=E_g-E_c$, the [local slope](data/physics.json) is

$$
 D'(r_s)=-[D(r_s)+T_g(r_s)-T_c(r_s)]/r_s.
$$

This gives +2.14 ± .02 µHa/e per unit of $r_s$ at 128/31. The formula follows by differentiating the kinetic and Coulomb prefactors separately. After refitting, an additional parameter-response term can appear away from stationarity. Use the [portable reduction](chaincheck.py) to check the cancellation and its uncertainty with the covariance intact.

The [pinned divergence controls](controls.py) trained on the 64/30 pilots gave [−.534 ± .180](data/cv128r31TU.json) for primary 128/31, close to the ordinary −.561 ± .182. The precision benefit is small and the block errors sometimes increase. Keep the original direct estimates.
