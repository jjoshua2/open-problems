# Can the balanced 26-electron state still learn from a new equation?

[Follow-up — physics-first training of 958 parameters and same-seed warmup tests](FIRST.md)

[Standard tests](EQUATION_TESTS.md) · [Source registration](https://github.com/jjoshua2/open-problems/commit/0c8f9f85fd140f0eb16a4725935ea46d0e022762) · [Protocol](adjust/lock.md) · [Full scores](adjust/summary.json) · [Direct trial](adjust_state.py)

**The old coefficients improved reliably on the square. The two proposed correlations remain uncertain.** Two fresh runs give **1.623 ± .397** µHa per electron over the capped 16-step reference. The older spectral and radial coefficients account for 1.399 ± .357. The paired additional saving of **.224 ± .087** from the compensated extension cleared the predeclared two-SE requirement. Both tests used independent chains and frozen coefficients. A [separate longer-warmup test](#independent-longer-warmup-check) reproduced the overall gain, but the extra saving fell to −.028 ± .120. The added value of compensation over simply fitting two coefficients is unresolved.

All savings are reference minus candidate in µHa/e. Error bars are one sampling SE. They exclude model selection and uncertainty from retraining. This is a variational fixed-node experiment at Γ with 13 up and 13 down. The polarized triangular 16 leaderboard entry, absolute ground-state errors, other sizes and other flow lengths are outside this test.

## What was missing?

The [previous Gaussian](RESIDUAL.md) on input coordinates is already in the adjustable charge shells. Instead let x denote the input coordinates in units of the square root of area and y the output of the old 16-step motion. For one representative of each ±k pair write

$$
G(x)=-\sum_k e^{-q^2/4} W(q^2/q_c^2)(|\rho_k(x)|^2-N)/N,\quad
q=r_s|k_{\rm physical}|,\quad q_c^2=14.5(4\pi/N).
$$

Here W(t) is one through 1/2, then $1-(2t-1)^2$ up to 1 and zero above. These q are dimensionless. The first square shell is $\sqrt{4\pi/26}$. Apply the same envelope to the moved density and **subtract the input value**. The second feature measures nonlinear response to the existing displacement.

$$
Y_1=G(y)-G(x),\qquad Y_2=\sum_i\frac{Q_i^2}{1+Q_i^2},\qquad
Q_i=\tfrac12 c_{\rm disp}\left|\sum_j\eta_{ij}r_{ij}\right|^2.
$$

Here $c_{\rm disp}$ is the native capped model's prefactor before clipping. At weak displacement the second feature starts at fourth order. The first begins with a density gradient dotted into the motion. Both amplitudes retain the old determinant and [explicit two-spin cusp carrier](arc_density.py). No new linear pair cusp is inserted. We did not derive a new exact cusp for the inverse map. Iterated backflow with nonlinear correlations has precedent in [Ruggeri, Moroni and Holzmann](https://doi.org/10.1103/PhysRevLett.120.205302). For energy optimization in derivative spaces see [Toulouse and Umrigar](https://arxiv.org/abs/physics/0701039). Here we test specific residuals and finite transferable amplitudes, without a priority claim.

## The compensation equation

Use the [mixed estimator](../HEG2D-mixed/THEORY.md) with log features F and per-sample energy $e+l^Tb+b^THb$. Compute $d=\langle l\rangle+2\operatorname{cov}(F,e)$ and $K=\langle H\rangle$ under reference weights. For J the full map Jacobian, $H=10^6(\nabla F)^TJ^{-1}J^{-T}\nabla F/(2NL^2)$ with physical cell length L. The quadratic is exact in each integrand. Reweighting changes the average, so K is a surrogate curvature for optimization.

Let X select old features and Y select the proposed additions. Block elimination gives

$$
R=Y-X(X^TKX)^+X^TKY,\qquad
u=-\tfrac12(R^TKR)^+R^Td,\qquad
\Delta b=b_{\rm old}+Ru.
$$

Then $X^TKR=0$ on retained directions. The predicted extra saving $u^TR^TKRu$ is independent of an old-only step. This is ordinary projection in a particular physical metric. A change of representation $Y\to Y+XA$ leaves the projected state unchanged for exact retained columns. The [unit tests](replay_adjust.py) verify this, a duplicate, and equivalence to an unrestricted joint solve. On real data we normalize columns, drop eigenvalues below $10^{-8}$ of the largest and retain 90 of 91 old directions on the source. Regularization and finite reweighting can break the simple additivity.

We used equal weights for fresh and balance, both existing square 50 ensembles. The control G has residual fraction $2.55\,10^{-10}$ and an exact coefficient identity before truncation. The two selected columns retain **1.67% and 11.16%** of their kinetic norms squared. Their univariate slopes after projection are .145 ± .038 and .710 ± .284, with the projection held fixed. [All 17 columns including the control](adjust/plan.json) were screened. This is selection data. The joint coefficients are −1.29338 and −.17802. The separate flow coefficient changes from −.13589 unadjusted to −1.35271 compensated. For quartic the separate coefficient even changes sign (+.0332 to −.1904).

[Retraining](adjust_fit.py) uses one step per orthogonal block. Start with four spectral and six radial terms, then eight charge, eight spin and a displacement readout, then 64 neural output weights. Each block shrinks the unpenalized step by $\max(0,1-\sum_j\mathrm{SE}(d_j)^2/\sum_jd_j^2)$ in kinetic-orthonormal coordinates using delete-chain errors. The primary old fit uses the first block. Its extension also moves all 91 old weights in the two fixed compensation combinations. The wider matched control independently trains all three blocks on both sides. The hidden features, backflow network and nodes remain fixed. This is partial retraining.

Protect each complete update by adding $C(u)=u/(1+u^4)^{1/4}$ to log amplitude, with $u=F^Tb-\mu$ centered on the training reference. Use $2C$ in the log weights and $C'l^Tb+(C')^2b^THb$ in the energy. On the compression grid the extra log probability ratio is at most 4. The raw 91-weight fit violated the pressure check on both training sets by more than 5000. Even the unbounded shrunk wide fit failed (+139 and +126). [Finite scores](adjust_score.py) retain these rejected results. Saturation alone does not cure statistical overfitting.

## Frozen results

| Change from old 16 | [50 A](adjust/new50_report.json) | [50 B](adjust/new50b_report.json) | Equal average | [46](adjust/new46_report.json) |
|---|---:|---:|---:|---:|
| Retrain ten old terms | 1.159 ± .490 | 1.640 ± .520 | 1.399 ± .357 | 1.493 ± .450 |
| Add both compensated terms to that refit | 1.310 ± .553 | 1.936 ± .571 | 1.623 ± .397 | 1.547 ± .472 |
| Increment over ten | .151 ± .121 | .296 ± .124 | .224 ± .087 | .054 ± .122 |
| Retrain all 91 | 2.292 ± .814 | 1.184 ± .796 | 1.738 ± .569 | 2.614 ± .871 |
| Wider refit plus both | 2.451 ± .811 | 1.542 ± .794 | 1.997 ± .567 | 2.627 ± .867 |
| Increment over 91 | .159 ± .123 | .358 ± .122 | .259 ± .087 | .013 ± .114 |
| Bare flow with the compensated strength | −4.059 ± .835 | −5.853 ± .819 | −4.956 ± .585 | −6.469 ± .818 |

The primary forecasts were 1.307 total and .157 incremental. The pooled SE is half the quadrature sum for the two independent runs. The wider fit gained .374 ± .531 over the primary model on the same samples. Its superiority is unresolved. On B the primary increment split by starting condition is +.603 versus −.032 (z=2.73), within the cutoff of 3 but a reason for caution. The bounded, unshrunk 91-weight update saved −.030 ± 1.511 on average despite a surrogate forecast of +5.103.

### Fairer scalar comparator

[Retrospective control](adjust/controls.json) added after seeing the first two runs. Optimize the two raw coefficients after the ten-term refit by replacing d with $d+2Kb_{\rm old}$ and using Y directly. This gives **−.14719 and −.07192** from source data. On the same two runs it saved **1.573 ± .354** in all, .174 ± .050 extra. Compensation beat it by only .050 ± .096. After the wider fit the corresponding advantage was .135 ± .092. At [46](adjust/new46_ablate.json) the simple version saved 1.631 ± .453. The large loss of the bare term diagnoses a strength mismatch. It cannot establish that projection is necessary. Use the two-coefficient version as a low-cost challenger.

## What transfers?

[Independent triangle at 50](adjust/newtri_report.json) · [Reused 42 triangle](adjust/tri42_report.json) · [Other square 50](adjust/far_report.json) · [42](adjust/metric_report.json) · [36](adjust/dense_report.json)

The square 46 test supports a gain for the whole frozen update. It does not resolve the incremental effect. **Frozen geometry transfer failed.** At triangular 50 the primary saving was −.0001 ± .0003 and its increment −.0013 ± .0067. The full update's argument had mean −6.071 and SD .071 with mean cap derivative .000121 versus .999916 on square A. [These diagnostics](adjust/audit.json) are unweighted over proposal positions. A constant shift is a harmless normalization for an unbounded log feature, but it matters *inside* a nonlinear cap. The corresponding shift on reused triangular 42 was −5.561. Replacing only the center with the target mean gave −2.297 ± 2.694 on triangular 50. Recomputing the physical projection from target coordinates and reference weights as well gave −.623 ± 1.431. The projected pair alone gave +.258 ± .226. Centering cannot by itself repair the old shape update.

For cross-cell transfer the original state retains its previous interpolation. We transfer changes in the eight square charge and spin coefficients by linear interpolation in normalized radius to zero at four. For the projection on the triangle we free the seven distinct target shells after interpolation. Otherwise the last two shells share one coefficient, spuriously breaking the exact Gaussian control. Native spectral and displacement prefactors scale internally, the quartic coefficient stays fixed, other increments and the center scale as $\sqrt{r_s/50}$. See [adapt](adjust_plan.py).

### A force prediction without target energies

[Secondary registration](https://github.com/jjoshua2/open-problems/commit/37597c155e7e4b5a232c774d1bc27741f4e56e70) after looking at six old ensembles, while A was running and before extracting its contrasts. This is separate from the primary transfer test. Add a third column, the sum of $(s-o)/(1+s+o)$ where s and o are the old capped costs of same- and opposite-spin displacements taken separately. Normalize each projected column R to unit kinetic norm and call the resulting matrix U. Set

$$
C=U^TKU,\quad f=\tfrac12 U^Td,\quad
\widehat f=\sqrt{50/r_s}(.3125,.25,.25)^T,\quad
\Delta b=-UC^{-1}\widehat f.
$$

This uses a target metric and center, without target energy labels. If log corrections scale as $\sqrt{r_s}$ at fixed dimensionless shape, the kinetic prefactor scales as $r_s^{-2}$ and the correction price as $r_s^{-1}$. Its square root suggests the force scale. The three numbers are rounded empirical estimates. The density exponent here is a hypothesis about **additional** corrections, unrelated to the 4/3 motion-amplitude interaction fit. Neither exponent is established by these tests.

| Draw | Measured flow, quartic, imbalance half-derivatives | Predicted three-term saving | One term | Two | Three |
|---|---|---:|---:|---:|---:|
| [50 A](adjust/new50_force.json) | .426, .156, .410 | .178 | .168 ± .118 | .174 ± .129 | .249 ± .139 |
| [50 B](adjust/new50b_force.json) | .473, .458, .343 | .178 | .195 ± .114 | .338 ± .130 | rejected |
| [46](adjust/new46_force.json) | .360, .006, .633 | .192 | .125 ± .113 | .062 ± .116 | .228 ± .125 |
| [Triangle 50](adjust/newtri_force.json) | .284, .512, 1.303 | .174 | .079 ± .160 | .261 ± .221 | .566 ± .476 |

All 12 derivative point estimates are positive, with correlated columns and large errors. The off-diagonal kinetic correlations across the four new cells ranged from .038 to .066 for flow with quartic, .238 to .312 for flow with imbalance, and .080 to .097 for quartic with imbalance. At 46 the quartic half-derivative was .006 ± .111 versus .261 predicted. The third-term increment there was .166 ± .069. On B, the three-term saving had start z=3.66. Splitting the chains into two disjoint calibration halves and applying each to the other did not fix this failure. Cross-calibrated three-term savings on A, 46 and triangular 50 were .252 ± .141, .206 ± .124 and .598 ± .524. The joint solve relative to treating the columns independently gave −.037 ± .041 at 46 and −.177 ± .226 on the triangle. There is no convincing advantage to that extra solve here. Cross-calibration is a sensitivity check, with SE conditional on the estimated transformations. It is not a new sample.

## Independent longer-warmup check

[Registration](https://github.com/jjoshua2/open-problems/commit/92fad0b718f94e13b695253616e99980f6ac4956) · [Paired results](adjust/newlong_report.json) · [Scalar comparator](adjust/newlong_ablate.json) · [Decisions and start splits](adjust/stress.json)

The original equal-average increment over the ten old terms was .416 ± .118 on uniform starts versus .015 ± .121 on compressed starts, a 2.37 SE difference. The corresponding **total** savings were 1.511 ± .512 and 1.600 ± .555. Because this sensitivity was concentrated in the increment, we froze one additional seed with 14400 warmup steps, triple the original, leaving the proposal, adaptation schedule, stride and retained count unchanged. This sample is kept separate from all registered averages.

| Square at 50 | Saving | Increment over corresponding old-only fit |
|---|---:|---:|
| Ten old coefficients | 1.155 ± .445 | — |
| Ten plus compensated terms | 1.126 ± .480 | −.028 ± .120 |
| Ten plus two small scalar updates | 1.207 ± .419 | .052 ± .066 |
| All 91 old coefficients | 2.000 ± .880 | — |
| All 91 plus compensated terms | 1.970 ± .904 | −.030 ± .120 |

The primary total passed again. **The new terms failed independent confirmation.** The primary increment was +.257 ± .183 for uniform and −.330 ± .126 for compressed starts, z=2.65. The time split was less pronounced (z=1.31). The arm's relative ESS was .687. None of these diagnostics crossed the rejection threshold. The same direction of start dependence after longer equilibration weakens a physical interpretation of the small effect. Chance fluctuations, proposal tails and slow mixing remain possible. The scalar control had start z=.44 and no clear additional saving. The compensated model trailed it by .080 ± .156. A longer warmup alone did not settle the issue.

**Practical choice.** The ten-term square refit is the conservative candidate. The wider 91-weight refit also deserves a dedicated comparison. Keep both new correlations experimental until independent sampling methods agree on their small marginal value. For a further test, compare independent proposal families and record the start interaction as an explicit endpoint before drawing. Retain the same gates and avoid selecting a seed that rescues a weak result.

## Reproducibility and boundaries

Use the [branch environment](MODES.md#replay) in this directory. Run **bash replay_adjust.sh** for checksum verification, fitting from source moments, the synthetic invariance tests, trial reconstructions from the compact arrays, and all diagnostics. Run **bash regenerate_adjust.sh** in a disposable copy to rebuild the large per-sample feature banks, including independent inverse-map sign, log and first derivative checks. Add **--sample** to draw the four initial tests and the separate warmup check again. Regeneration overwrites data, requires about 1.1 GB of extra space and can change file hashes. To evaluate frozen states use [adjust_state.model](adjust_state.py) with (False,50) for the ten-term refit or pass a third argument such as shape_dual, eb_dual or shape_solo. The input is a batch of 52 Cartesian coordinates in bohr.

The archive stores the new draws, base evaluations, old 16 reference arms and compact projections for time and chain replay. [Independent wavefunction checks](adjust/inverse.json) matched to better than $2\,10^{-12}$. Training used fresh and balance at 50. The exploratory unbounded comparisons and an early tanh limiter on old data informed the protocol. All old ensembles count as retrospective. The prior rejected hold sample is excluded. This study leaves the earlier unsafe checkpoints and leaderboard submissions untouched.

Each of the initial four simulations uses 24 local chains alternating uniform and .14-compressed starts, 4800 warmup steps, 80 retained every 64 steps, spin swaps every four, with the saved square fresh proposal scaled in density or the triangular balance proposal. The [draw code](adjust_draw.py) corrects for the guide. We kept every chain and the [standard gates](EQUATION_TESTS.md). Samples are correlated across trial comparisons. A passed compression grid and diagnostics cannot rule out undiscovered modes. No performance claim is made for full hidden-layer retraining or arbitrary system size.
