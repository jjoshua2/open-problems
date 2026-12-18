# Spin, charge and momentum-dependent backflow

These CPU experiments extend [the previous paired states](../nodes/README.md). Scope is the balanced, closed-shell Gamma sector, with 14 electrons in a cubic cell and 26 in a square cell. The 74-electron square experiment uses a separate two-determinant baseline. The original SJB parameters are due to patunz, with additional lineage in [inputs](../inputs.json), [square weights](../return/weights.json) and the [nine pinned PRs](../nodes/data/refs.json). The supplied Gemini notes motivated the spin, resolvent and curvature tests.

**Positive savings mean lower energy.** All energies and one-standard-error ranges use µHa per electron. Direct energy is the sample mean from a walk on the named candidate. Paired savings use common configurations, reweighting each comparator to its own density. The uncertainty on a paired saving can be much smaller than the uncertainty on a direct mean. These are research runs, without official QMBL validation. PRs are unchanged.

## Candidates

Use [state.py](state.py) with the entire NPZ dictionary in float64 and Cartesian bohr. Do not add the new parameters to the old weights. The 19-element node vector skips orbital dressing, the 23-element vector includes it. The existing 17-element states also work. JAX uses build(instance). The direct walks used the independent native implementation, except for the positive spin test.

The first three are the cleanest tests of the combined model. For PR 41 require another kinetic check. The numbers refer to [these pinned heads](../nodes/data/refs.json), checked against GitHub on December 18. Use the earlier cubic interpolation files for the intermediate densities below.

PR | Cell | Weights | Direct energy | Saving vs previous nodes | Saving vs PR
---|---|---|---:|---:|---:
52 | 14/30 | [cycle-14_30.npz](cycle-14_30.npz) | −22980.55 ± 2.23 | 4.37 ± 0.72 | [28.66 ± 2.77](data/cycle-14_30.json)
50 | 14/60 | [all-14_60.npz](all-14_60.npz) | −12380.97 ± 0.95 | 1.97 ± 0.25 | [19.01 ± 0.89](data/vs50.json)
65 | 14/90 | [all-14_90.npz](all-14_90.npz) | −8519.93 ± 0.47 | 1.68 ± 0.20 | [15.24 ± 0.87](data/vs65.json)
42 | 26/30 | [all-26_30.npz](all-26_30.npz) | −31948.68 ± 1.13 | [2.82 ± 0.37](data/repeat26_30.json) | [11.48 ± 1.69](data/vs42.json)
41 | 26/20 | [all-26_20.npz](all-26_20.npz) | −46351.70 ± 1.98 | [2.84 ± 0.49](data/repeat26_20.json) | [15.12 ± 2.41](data/vs41.json)

For 26/30 and 26/20 these numbers come from longer independent 40 × 2,048 repeats after the first log-amplitude mixing checks failed. The repeat log R-hats were 1.00972 and 1.00853. The kinetic differences were 1.85 and 2.31 SE. PR comparisons use every fourth configuration of these repeats. The earlier [41 comparison](data/first41.json) remains available. On the smaller cubic cell the PR comparator weight ESS fractions were 81%, 64% and 53% in the order above. For 26/30 and 26/20 they were 53% and 69%. All five models passed their equilibrium compression panels. The estimates are conditional on these checks and have not been submitted.

The interpolated models keep their original [nodes evaluator](../nodes/state.py). Fresh direct walks of 48 chains × 1,536 positions gave the following results against the unified determinants.

PR | Radius | Weights | Direct energy | Saving | Comparator weight ESS
---|---:|---|---:|---:|---:
51 | 40 | [params-14_40.npz](../nodes/params-14_40.npz) | −17840.79 ± 1.04 | [21.43 ± 1.01](data/walk14_40.json) | 86%
49 | 70 | [params-14_70.npz](../nodes/params-14_70.npz) | −10746.72 ± 0.47 | [15.53 ± 0.93](data/walk14_70.json) | 57%
44 | 80 | [params-14_80.npz](../nodes/params-14_80.npz) | −9501.68 ± 0.60 | [14.32 ± 0.73](data/walk14_80.json) | 36%

At 40 the two kinetic estimators differed by 2.08 SE. At 80 the even–odd chain contrast was −2.25 SE and the largest raw comparator weight was 270. The estimates support long verification. They do not establish a universal interpolation exponent.

## What the spin control measured

The reported +0.08, −0.04 pair contains both charge (+0.02) and spin (+0.06) in the half-sum and half-difference convention. The change from +0.02, +0.04 includes a −0.01 charge change. Also a periodic Gaussian at width 1.35 contains multiple reciprocal shells. Equal energies on one small sample cannot identify the fields. Our earlier fits included four correlated widths and two additional fields on displaced coordinates. Inspecting the widest pair alone does not identify the total response.

Cell | Parent parallel, opposite | Direct loss from replacement
---|---|---:
14/30 | −0.00589, +0.11877 | [139.68 ± 2.99](data/walk14_30.json)
26/30 | +0.06004, +0.05724 | [12.23 ± 1.08](data/walk26_30.json)

Both swap estimates compare on new target draws. Weight ESS was only 22% in the first case. The 14/30 direct mean rose to −22834.84 ± 3.68 from −22974.94 ± 1.68. Independent [JAX sampling](data/spin-14_30.json) with the fundamental spin term +0.014 and the original coefficients unchanged gave −22933.83 ± 5.71, a paired **loss of 37.99 ± 4.17**. The [earlier reverse-direction screen](data/spin14_30.json) found a loss of 37.63 ± 3.41. That JAX test used 32 uniform starts, 2,000 warmup moves, 192 retained configurations per chain and stride 56. Local energies used the native derivatives. The supplied weaker FULL-REF was a different wavefunction, so this tests transfer of its proposed update.

## A charge initialization that transfers better

For each axis, use reduced coordinates and k = 2π/L. With a spin label s equal to ±1 let

$$
 F_{i,a}(b)=k b_i\sum_j b_j\sin(k(x_{i,a}-x_{j,a})),\qquad
 y'=y+\gamma_s F(s)+\gamma_c F(1).
$$

The [fixed rule](LOCK.md) uses $\gamma_c=0.01/k^2$ and zero spin. This adds a fixed multiple of the unnormalized sine sum to the orbital phase k y, so no fitted length is needed. Sums of sine and cosine give linear work in particle count at fixed dimension. The density sum itself varies with particle count. The coefficient is a candidate initialization, without an asymptotic scaling claim.

The [screens](study_modes.py) suggested positive charge slopes at all eight cells. The following [test](rule.py) used the next saved position within each stride, which is correlated with the development samples. These are diagnostic estimates. Neither fitted exponents nor independent validation can be inferred from the number of positive signs.

Cell | Charge coefficient | Offset-sample saving
---|---:|---:
14/30 | .00382 | [0.31 ± 0.24](data/law14_30.json)
14/60 | .00382 | [0.06 ± 0.06](data/law14_60.json)
14/90 | .00382 | [0.13 ± 0.04](data/law14_90.json)
26/10 | .02069 | [2.93 ± 1.09](data/law26_10.json)
26/20 | .02069 | [1.06 ± 0.34](data/law26_20.json)
26/30 | .02069 | [0.45 ± 0.13](data/law26_30.json)
74/10 | .05889 | [4.84 ± 1.24](data/law74_10.json)
74/20 | .05889 | [−0.12 ± 0.42](data/law74_20.json)

[Fresh 26/10 sampling](data/law-26_10.json) saved 5.11 ± 1.16 relative to our 17-parameter nodal checkpoint. The comparison to [PR 45](data/vs45.json) is only 5.01 ± 5.26. Keep this on hold.

### The 74-electron transfer remains on hold

The 74/10 weights and evaluator are [law-74_10.npz](law-74_10.npz) and [square74.py](square74.py). These use the order-2 amplitude in [wave](../wave/README.md), with no AGP or orbital dressing. The comparison is to that archived state, without a claim against a current PR. Do not pair these weights with the 14/26 evaluator.

The [first random walk](data/law-74_10.json) gave −1.73 ± 2.53 savings with energy R-hat 1.024 and log-amplitude R-hat 1.102. It failed mixing. Two new gradient-guided Metropolis walks with alternating uniform and compressed starts gave [3.79 ± 0.77](data/langevin74_10.json) and [2.86 ± 0.73](data/replicate74_10.json). Both log R-hats were below 1.007. An early consistency assertion caught a scoring bug in the gradient-guided path. The chain buffer contains positions in its trailing columns. We reran with the actual gradients evaluated at those positions and checked local energies against the independent pair-determinant implementation. No failed energy estimates were used.

**Diagnostic failure.** The kinetic estimator differences were +125.57 ± 51.17 and +179.34 ± 64.21. A [pooled audit](data/gap74.json) found +154.52 ± 41.65 for the new model and +156.06 ± 41.78 for its parent reweighted on the same draws. These are correlated. For the candidate the positive factor supplied +1.11 ± 30.55 and the determinant +153.41 ± 28.56. The smallest individual total was −122886. Near a simple zero a squared logarithmic gradient generally has an infinite second moment under the squared wavefunction. The chain SE here can underestimate uncertainty.

The [diagnostic](gap.py) splits the score identity into two divergence tests. For the determinant term use the vector field H times grad log |D|, where H = |D|² / (|D|² + a²). The divergence includes the derivative of H. With log a at the pooled median log determinant, the candidate total dropped to +17.95 ± 30.82. Intermediate offsets retain larger discrepancies. This exploratory alternative is consistent with sensitivity to rare samples near zeros. It does not certify mixing or replace the original failed check. An independent sampler that oversamples small determinants would be the next test.

## Resolvent and refit controls

For occupied plane waves, including the constant, multiply their complex amplitudes by

$$
 1+\sum_{0<|g|^2\le4}\left[(a+bQ)R Z_c + d Q R Z_s + t Q\,1_{|g|^2=1,\ p\cdot g=0} Z_c\right].
$$

Here p and g are integer momentum labels. The actual wave vectors include the factor k. With $b_i=1$ or $s_i$ for the two channels,

$$
 Z_i(b,g)=b_i e^{ikg\cdot x_i}\sum_j b_j e^{-ikg\cdot x_j}-1,\quad
 R=\frac{e^{-0.06 k^2|g|^2}}{0.4+k^2(|g|^2/2+p\cdot g)}.
$$

Q selects final momenta outside the occupied ball. This mask on the momentum labels is not an exact projector on the backflow-transformed orbitals. Added pairing shells retain their original form. The four weights in order are node[19:23]. Form the pair determinant with real and imaginary columns. A dressed orbital changes magnitude as well as zeros. In particular the constant orbital can supply an amplitude correction. We avoid dividing by that orbital near its zeros. The measured variational energy difference cannot be assigned solely to node movement.

The literal coefficient −0.025 on the unprojected charge denominator lost [8.82 ± 0.65](data/fit14_90.json) at 14/90. The analogous 26-electron comparisons have only 1–2% weight ESS and are unreliable. The solution was to optimize the occupied and virtual responses together with the original parameters. The signed tangent solve uses a 10⁻⁵ parameter step, symmetrized energy matrix and a scaled diagonal shift of at least .003. The full fit used the first half of the original chains at stride three. Small six-direction screens used stride six. Separate chains from the same banks supplied development checks. See [modefit.py](modefit.py) and the [frozen plan](LOCK.md). Fresh direct comparisons use 36 chains × 1,024 observations after 2,000 warmup moves at stride 14. All controls were refit on the same training rows.

These columns each compare a full 23-parameter step against a different reference. The last column isolates the gain of adding the four orbital directions while allowing all common parameters to refit.

Cell | Over previous checkpoint | Over 17-parameter refit | Over 19-parameter refit
---|---:|---:|---:
[14/30](data/all-14_30.json) | 0.96 ± 0.66 | 0.96 ± 0.42 | 0.73 ± 0.38
[14/60](data/all-14_60.json) | 1.97 ± 0.25 | 0.47 ± 0.11 | 0.43 ± 0.10
[14/90](data/all-14_90.json) | 1.68 ± 0.20 | 0.21 ± 0.05 | 0.18 ± 0.04
[26/20](data/all-26_20.json) | 2.80 ± 1.03 | 1.89 ± 0.95 | 0.92 ± 0.53
[26/30](data/all-26_30.json) | 2.94 ± 0.67 | 2.62 ± 0.39 | 1.66 ± 0.35

The square rows in this ablation table remain provisional. The first log-amplitude R-hats were 1.0145 and 1.0180. Longer independent runs retest the total gain only. The orbital increment on the square grid needs its own repeat. The cubic estimates at 60 and 90 are the stronger evidence for that increment. The 17-parameter parent at 14/90 and 26/30 already includes the previous amplitude response.

## Amplitude response

For a positive amplitude change exp(d) on the same determinant, the reweighted local energy can use the original energy plus $K|\nabla d|^2$, where $K=500000/(N r_s^2)$ in these units. For a limited log amplitude with first derivative features F centered under the reference, the quadratic coefficient includes the kinetic Gram matrix, $2\langle(E_L-\bar E)F F^T\rangle$ and a limiter second-derivative term. The energy-weighted matrix can have negative eigenvalues. [curvature.py](curvature.py) clips negative eigenvalues after whitening by a regularized kinetic Gram matrix. This differs from treating the raw covariance as positive semidefinite.

Fit on 18 chains and test on 18 disjoint chains from the first direct walks. Savings with a plain gradient metric and with the added clipped weight curvature were respectively 3.33 ± 0.48 and 3.30 ± 0.44 at [14/30](data/curvature14_30.json), 0.83 ± 0.16 and 0.87 ± 0.15 at [14/60](data/curvature14_60.json), and −0.09 ± 0.10 and −0.04 ± 0.08 at [14/90](data/curvature14_90.json). The limiter term made very little difference in this regime. These tests use the existing fields and do not settle the question for new quartic features.

A subsequent [fresh 32 × 1,280 walk](data/cycle-14_30.json) on the weight-curvature candidate at 14/30 found 2.16 ± 0.32 over the new nodal model, 4.37 ± 0.72 over the older nodes checkpoint and 28.66 ± 2.77 over the pinned PR. The amplitude readjustment helped. The screen supplies no evidence of superiority over a plain gradient-metric update there. The 60 response is a screen only. No new amplitude weights are recommended at 90.

## How much scope is left at 14/90?

A small [fixed-node diffusion pilot](projector.py) uses the positive factor from nodes/response-14_90 for both a plane-wave Slater determinant with backflow turned off and the earlier paired determinant. The latter is the 17-parameter nodal model. Neither is Gemini's SJ1. The new 23-parameter model was not used in the projector.

Time step (a.u.) | Slater | Paired | Paired acceptance
---:|---:|---:|---:
30 | [−8525.54 ± 0.63](data/slater30_128.json) | [−8531.44 ± 0.50](data/paired30_128.json) | 96.6%
60 | [−8524.92 ± 0.62](data/slater60_128.json) | [−8531.17 ± 0.67](data/paired60_128.json) | 91.3%
100 | [−8526.53 ± 1.44](data/slater100_128.json) | [−8532.20 ± 0.63](data/paired100_128.json) | 83.0%
Linear intercept | −8525.19 ± 1.08 | −8530.98 ± 0.75 |

[Inverse-variance fits](data/projector.json) give a difference of **5.80 ± 1.32** between intercepts and a paired intercept roughly 12 below the previous variational mean. Allowing only a quadratic time dependence gives −8531.22 ± 0.50 for paired. The statistical errors exclude systematic effects. At step 60 doubling the paired population shifted the estimate by [−1.37 ± 0.70](data/paired60_256.json). The finite-population, projection-length and branching errors remain unresolved. This cannot establish a precise floor or a change in topology.

Each of eight independent random streams per time step uses 128 walkers initialized from the paired VMC archive. The two halves of warmup first equilibrate without weights and then with branching. Use Gaussian proposals with bounded per-particle drift, a full Metropolis ratio, and rejection of sign-changing endpoints. Adjust the branching interval by the accepted fraction of squared noise. Symmetric endpoint energies are clipped for branching only at ±450 times the square root of 60 over the time step around −8520. Use systematic resampling below 70% weight ESS and report untruncated weighted mixed local energies. This implementation borrows ideas from [Umrigar, Nightingale and Runge (1993)](https://www.phys.uri.edu/~nigh/documents/JChemPhys_99_2865.pdf). It uses its own population control and global proposals. The two Slater time halves at 100 differ by −2.68 ± 1.48. The next useful check would vary both population and projection length at fixed physical time step.

## Numerical checks and cost

[JAX on 14/30](data/jax14_30.json) and [26/30](data/jax26_30.json) checked a nonzero perturbation in all six added directions. The log, gradient and log Laplacian agree with the native calculation to 1.2 × 10⁻¹² or better. The checks include sign under exchange, spin interchange, periodicity, translation, axis reversal and inversion. These tests caught a wave-vector ordering error in the first portable implementation. Sorting by shell before dressing the occupied orbitals fixed it. The initial failed implementation never produced training data. The JAX spin walk used the corrected version.

The new fast proposal code reuses the original amplitudes, radial fields and phases. The [14/90 median](data/export-all-14_90.json) fell from 86.8 to 49.7 µs per native log evaluation, compared with 34.3 for the previous fused 17-parameter model. At [26/30](data/export-all-26_30.json) the corresponding numbers were 170.3, 76.9 and 67.5 µs. The [26/10 charge-only](data/export-law-26_10.json) change was within timing noise. Measurements use one thread and exclude gradients, local energies, JAX and compilation. The derivatives remain more expensive for dressed orbitals. Only the repeat walks used the fast 23-parameter path.

Checkpoints with very small overlap can yield misleadingly small error bars. The ESS fractions here track weights, not chain autocorrelation. Paired uncertainties use leave-one-chain-out errors, absolute errors use chain means, and rank-normalized split and folded R-hat monitor each walk. The [PR comparison](against.py) uses the same positive-factor gradient identity as the previous study. Do not sum estimates from different walks. The strict uniform compression stress that previously failed for the parent models was not established here. The equilibrium panels are separate diagnostics.

## Reproduction

Start in research/heg-periodic-fields with Python, NumPy, SciPy, C++17, OpenMP and CPU JAX with float64. Run the short path to build the native routines and compare the stored files with the portable evaluators. The full path also regenerates the earlier sample banks, fits and simulations. Use a disposable checkout with network access to pinned public data and several GB of scratch space. The short replay passed for all eight exports. The experiments were executed in stages. The long replay script has not been tested end to end.

~~~sh
bash modes/replay.sh
bash modes/replay.sh --full
~~~
