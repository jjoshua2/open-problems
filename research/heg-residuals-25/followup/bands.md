# Can two Fourier bands predict a useful correction at another density?

**The two cubic parents independently select the same opposite-spin
direction.** Increase the log-amplitude coefficient near |h| = 4 and
decrease it near |h| = 5. In the square the strongest direction at
rₛ = 40 largely disappears at 30. These are exploratory derivatives of
energy at the parent state. The [finite changes](README.md) come from
separately testing the wider fits.

## How the bands were chosen

I used the archived [split-chain profiles](evidence/) without generating
new samples. A band is a normalized triangular average over reciprocal
vectors h, centered at j and zero outside j ± 0.5, with the low shells
excluded as in the [verifier probe](https://github.com/jjoshua2/open-problems/blob/0b3c3461204f497d108d68b07ee429789c6c20da/verifier/qrec_verify/heg_bands.py).
The physical wavevector is 2πh/L. For the cubic cell the opposite-spin
feature averages 2 Re(ρ↑ ρ↓*)/N. Define Zⱼ by centering the feature and
dividing by its own training standard deviation in each run.

1. Consider all 14 charge bands in the polarized square or all ten
   spin-resolved bands in the cube. Use the first half of the chains.
   For each sign, rank a band by the **smallest** predicted downhill
   slope in chain standard errors across the training runs. For example,
   a positive coefficient scores well when the slope is consistently
   negative. Choose the best band for each sign.
2. Repeat with the two parent runs at each density separately, then all
   four together. Use the second half of each run's chains to evaluate
   the slope for δ log|ψ| = t (Z₊ − Z₋) at t = 0. The scale of each
   feature stays fixed within a run. The corrected states never enter
   the ranking.
3. The archived marginal errors omit the covariance between bands.
   Their sum bounds the estimated standard error of the difference by
   the triangle inequality. The table gives **slope (upper bound on SE)**
   in µHa/e per unit t. A negative slope favors a small positive step.
   The bounds describe sampling uncertainty only.

This is a retrospective comparison. I saw the individual profiles before
choosing the rule. The split tests its behavior on separate chains, with
no adjustment for selection. The different normalizations prevent treating
these as identical finite perturbations. All entries use the same profiles
as the existing study.

## Cubic cell with 7+7 electrons

Both densities alone and the joint ranking select opposite-spin **Z₄ − Z₅**.
The columns separate the two types of sampler.

| State | Collective | Single electron |
|---|---:|---:|
| #51, rₛ = 40 | [−43.49 (4.85)](evidence/profile-510270.json) | [−46.51 (5.39)](evidence/profile-510271.json) |
| #50, rₛ = 60 | [−21.45 (2.21)](evidence/profile-500301.json) | [−20.37 (2.31)](evidence/profile-500302.json) |
| Wider radial3.py, rₛ = 40 | [+3.75 (5.91)](evidence/profile-510280.json) | [−0.89 (6.27)](evidence/profile-510281.json) |

All four parent slopes have magnitude above 8.6 times the summed error.
On the wider rₛ = 40 state the residual slopes are much smaller. The
marginal errors alone cannot establish a zero slope. The original
[matched test](README.md#a-spin-selective-signal-near-l5) isolated the
|h| = 5 term at 40. A matched finite-step test of the two bands together
at 60 remains open.

The fitted **unstandardized** opposite-spin weights, charge minus spin,
also have a common sign pattern. The [fit at 40](transfer3.json) has
(+0.0220, −0.0839) and the [refit at 60](adapt-50.json) has
(+0.0596, −0.0480) for K8 and K10. Their relative sizes differ substantially.
The agreement is descriptive because the fits and profiles share data.

## Polarized square with 21 electrons

Values within cells follow seed order, which reverses the move order on
the #39 parent. All directions below use charge bands.

| Ranking inputs | Direction | #39 at 40, [390253](evidence/profile-390253.json) and [390254](evidence/profile-390254.json) | #38 at 30, [380301](evidence/profile-380301.json) and [380302](evidence/profile-380302.json) |
|---|---|---:|---:|
| Only 40 | Z₇ − Z₉ | −35.38 (2.06), −33.84 (1.64) | +2.76 (2.23), +0.34 (2.48) |
| Only 30 | Z₆ − Z₁₁ | −12.88 (1.69), −13.05 (1.48) | −30.88 (1.77), −31.78 (2.39) |
| Both | Z₆.₅ − Z₁₁ | −16.50 (1.97), −17.10 (1.45) | −30.57 (2.15), −32.20 (2.61) |

On square.py at 40 the joint direction gives [−1.43 (1.53)](evidence/profile-390270.json)
and [−4.80 (2.00)](evidence/profile-390271.json). The second sampler
suggests some residual slope. The first does not resolve it.

## A discriminating next test

Freeze the 3D direction on independent pilot chains at rₛ = 60. Compare
a positive step against the reverse direction, each band alone, matched
same-spin steps and the unchanged parent. Use new seeds, both move families
and the actual local-energy difference in addition to gradient cost.
A common sign pattern could arise from the parent ansatz or from the box.
At fixed rₛ, changing the cubic particle count from 14 to N separates fixed
indices (4, 5) from fixed physical wavevectors, whose centers scale as
(N/14)^(1/3) times (4, 5). The current data cannot establish a universal
length or a phase.

## Reproduction and export checks

The optional [audit](inspect.mjs) reads only the committed profiles,
source and fits. Run `node followup/inspect.mjs` from the experiment
directory. The [saved output](evidence/inspect.json) came from the same
functions in V8 with repository contents supplied in memory. The Node
filesystem wrapper was not run in the offline workspace. The Python
verifier has no dependency on Node.

The audit also compared each refit with the corresponding copied state
that passed derivative checks. Outside the coefficients and one comment
the expressions matched. For the square, summing the full signed disk
and folding the triple subtractions into the pair weights reproduced
178 exported values to within 1.1 × 10⁻¹⁹. All 39 cubic values matched
exactly, including both triple coefficients and the center. The check
rejected individual changes to a grid weight, a triple scale, the cubic
coefficients, the coordinate scale and the nonlinear function. It also
rejected a changed profile seed and a zero training error. Reversing all
test slopes reversed the contrasts and preserved the chosen bands.
The [full JAX derivative checks](verification.md#interrupted-work)
for the two refits remain unresolved.
