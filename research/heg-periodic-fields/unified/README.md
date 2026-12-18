# One projected spin and charge field for six cubic densities

**Use [state.py](state.py) with one matching checkpoint below.** All six cubic candidates improved on both previous research models in fresh CPU walks. The strongest paired result is **44.76 ± 0.47 µHa/e** over the sixth-order plus spectrum model at radius 90. The independent repeat puts the two-run mean at **−8505.58 ± 0.24 µHa/e**. No official verification or record claim.

## Which weights to try

All cubic cells have 14 electrons, 7 per spin, simple cubic Gamma. Each energy is the first direct spin run. B is the earlier sixth-order field plus neutral spectrum. Free is the 106-parameter residual in [the preceding study](../wave/README.md), fitted separately at each radius. Raw is the new projection refitted without spin powers. Positive savings mean lower energy. All numbers are µHa per electron, with one sampling standard error.

Radius and weights | PR to test | Direct energy | Saving vs B | vs Free | vs Raw | Data
---|---|---:|---:|---:|---:|---
[90](params-rs90.npz) | [65](https://github.com/quantum-many-body-leaderboard/open-problems/pull/65) | −8505.55 ± 0.34 | 44.76 ± 0.47 | 4.94 ± 0.12 | 1.15 ± 0.06 | [run](data/spin90.json)
[80](params-rs80.npz) | [44](https://github.com/quantum-many-body-leaderboard/open-problems/pull/44) | −9487.83 ± 0.37 | 35.46 ± 0.38 | 2.97 ± 0.08 | 1.21 ± 0.07 | [run](data/spin80.json)
[70](params-rs70.npz) | [49](https://github.com/quantum-many-body-leaderboard/open-problems/pull/49) | −10731.22 ± 0.48 | 25.12 ± 0.28 | 2.13 ± 0.08 | 1.38 ± 0.07 | [run](data/spin70.json)
[60](params-rs60.npz) | [50](https://github.com/quantum-many-body-leaderboard/open-problems/pull/50) | −12361.34 ± 0.49 | 15.82 ± 0.25 | 1.86 ± 0.07 | 1.47 ± 0.07 | [run](data/spin60.json)
[40](params-rs40.npz) | [51](https://github.com/quantum-many-body-leaderboard/open-problems/pull/51) | −17820.89 ± 0.75 | 8.57 ± 0.20 | 1.70 ± 0.08 | 1.16 ± 0.07 | [run](data/spin40.json)
[30](params-rs30.npz) | [52](https://github.com/quantum-many-body-leaderboard/open-problems/pull/52) | −22948.94 ± 1.39 | 8.86 ± 0.17 | 1.72 ± 0.10 | 0.88 ± 0.07 | [run](data/spin30.json)

B matches the arrays at [c1af603](https://github.com/jjoshua2/open-problems/tree/c1af60376eccc0a25cd740f0380b469383544694/qmbl-heg3d-periodic-fields) for 60, 70, 80 and 90 used by the checked revisions of PRs 50, 49, 44 and 65. [Verification for 60–80](verify_pr.py) and [90](../wave/verify65.py) gave zero maximum discrepancy. At 30 and 40 the comparison is to the same research baseline, while the PRs still used earlier angular forms when checked. Always check the current head.

The new state replaces the entire older stack. Load the NPZ as a dictionary of arrays without stacking or adding the old H, S or residual terms. Use Cartesian bohr, float64 and state.py:build. The [square entry point](square_state.py) uses its own weights. The Python modules need only NumPy for single configurations and JAX for batched build. We tested NumPy and C++ here. Grok should run JAX and the actual verifier, particularly long-chain convergence, before deciding which PRs to change. Do not use the paired research gains as official scores.

## Why one solve worked

Let the current sampled state be the original patunz SJB times $e^Y$. Use spacing coordinates and $K=500000/(N r_s^2)$ for energies in µHa/e. For a positive multiplicative change $e^V$ that preserves nodes, integration by parts gives

$$
E_{new}=\frac{\langle e^{2V}(E_{loc}+K|\nabla V|^2)\rangle}{\langle e^{2V}\rangle}.
$$

For fitting only, retain the linear covariance term and the positive gradient penalty. With $V=c^TF-Y$, the surrogate is $2\operatorname{Cov}(E_{loc},V)+K\langle|\nabla V|^2\rangle$. The normal equations are

$$
(A+10^{-5}\operatorname{diag}A)c=d-K^{-1}\operatorname{Cov}(F,E_{loc}),\quad
A_{ij}=\langle\nabla F_i\cdot\nabla F_j\rangle,\quad
d_i=\langle\nabla F_i\cdot\nabla Y\rangle.
$$

This projects the existing amplitude and its energy correction together. The discarded weight-curvature terms mean this is an approximate fit. All comparisons use the full ratio or direct sampling. The [projection code](projection.py) streams blocks, accumulating a small matrix without retaining a per-draw Gram matrix or iterating over large reweighted objectives. Producing the reference samples still costs compute. Applying the solve to a poor initial distribution is untested.

The deployed field is $C_6(c^TF+b)$, where $C_A(t)=t[1+(t/A)^6]^{-1/6}$ and $b$ cancels the training mean. It contains 32 local features from the [previous study](../wave/README.md), 12 charge powers and 12 spin powers. Each shell sums $|\rho_\uparrow\pm\rho_\downarrow|^2-N$ over one vector per opposite pair through squared index 13. Both channels use the same sines and cosines. With the original 36 coefficients this gives 93 parameters. The comparison with Raw measures the value of the extra basis after both fits. It does not isolate a unique physical spin energy.

The early [development fit](fit.py) used 16 of 32 B chains, with the other 16 for screening. At 90 a wide single field trained by direct ratio minimization fell to 1.4% effective weight fraction on that screen. Training the linear projection closer to its target avoided this failure. [Free was frozen](https://github.com/jjoshua2/open-problems/commit/17a3f6323cdd50d72a34d990e59f267c4be63366) before new walks. The first 32 of 128 Free chains fitted the projection. The other 96 evaluated the candidates and informed the choice of cap 6. [The six selected states were frozen](https://github.com/jjoshua2/open-problems/commit/296c17752194730a3906e8b34bf7448cf6af2ec3) before the final independent walks above.

## Transfer across densities

Scaling the entire correction from 60 by a single power failed. The [locked test](LOCK.md) kept both old coefficients at −1 and centered on unlabeled target features. Interpolation of the 44 raw coefficients used donors 30, 60 and 90. The table gives the energy cost against the target tie refit. Small negative estimates favor transfer.

Target | Single donor, power 4/3 | Best of five single powers, retrospective | Linear interpolation in radius
---|---:|---:|---:
[40](data/test40.json) | 18.50 ± 0.23 | 12.56 ± 0.22 at 2 | 2.02 ± 0.10
[70](data/test70.json) | 1.68 ± 0.13 | 1.61 ± 0.15 at 2 | −0.03 ± 0.03
[80](data/test80.json) | 4.90 ± 0.18 | 4.90 ± 0.18 at 4/3 | −0.07 ± 0.05

For the **new spin model**, linearly interpolating its field alone cost 2.08 ± 0.09 at [40](data/transfer40.json), 0.025 ± 0.027 at [70](data/transfer70.json) and 0.263 ± 0.041 at [80](data/transfer80.json). Interpolating the base radial pair terms as well reduced those costs to **0.33 ± 0.05, −0.022 ± 0.025 and 0.188 ± 0.037**. For a term $a_j(r-r_c)^3r^j$ interpolate $a_j r_s^{j+3}$, then divide by the target scaling. The linear cusp constraint in spacing units is preserved. Target backflow stays fixed and the new field is recentered on 3,072 unlabeled target samples. Adding base Fourier interpolation too cost 0.53 at 40. This [follow-up](transfer.py) was motivated by the miss at 40 and reuses the evaluation bank. It suggests a correction for future testing, without establishing a universal exponent or transfer to unseen sizes.

## What carried back to 2D

The first eight reciprocal shells in the square 74-electron cell end at $q=1.49$ in spacing units. The first cubic shell starts at $q=1.61$. Copying the shell count missed the wavelength range where the 3D spin fit worked. Adding eight low spin shells to the single-field projection lost 7.13 ± 4.20 at [74/10](data/square74_10.json) and 0.72 ± 0.39 at [74/20](data/square74_20.json) relative to the corresponding charge-only projection.

We then switched to physical wave numbers. Add a bounded residual to the existing [joint square model](../return/README.md), with separate piecewise-linear charge and spin weights at $q=2.25,3,3.75,4.5,5.25$, zero at 1.5 and 6 and outside this interval. The [development screen](bands.py) used ridge 0.01, first 12 chains for fitting, next 12 for selection. We [froze the high band](https://github.com/jjoshua2/open-problems/commit/f50d43e0e81cab14be931b8ba7fb005620fdcf08) before fresh 24 × 768 joint-reference draws per density. Each retained every fourth step following 1,200 warmup steps.

Weights | Saving vs joint | Saving vs dropping only spin | Weight ESS fraction | Reference kinetic gap
---|---:|---:|---:|---:
[74/10](square74-rs10.npz) | [3.97 ± 0.45](data/check74_10.json) | 0.06 ± 0.17 | 0.988 | 130.52 ± 65.94
[74/20](square74-rs20.npz) | [1.08 ± 0.11](data/check74_20.json) | 0.28 ± 0.08 | 0.994 | −16.55 ± 41.00

The first result is mainly charge. The second has a measurable spin contribution under the frozen ablation, which holds all the other weights and the offset fixed. Try [74/20](https://github.com/quantum-many-body-leaderboard/open-problems/pull/57) first for the cleaner kinetic check. [74/10](https://github.com/quantum-many-body-leaderboard/open-problems/pull/55) needs another kinetic check. These are paired research comparisons to joint, not direct comparisons to either PR. There has been no independent target walk of the new square states. Both equilibrium compression panels on the reference passed. Uniform failures were unchanged in count at [7](data/probe74_10.json) and [8](data/probe74_20.json) of 2,048. [114/10](data/bands114_10.json) remains exploratory because of the earlier kinetic discrepancy. A fully polarized cell has identical charge and spin power, so an independent spin channel would be redundant there.

## Precision, speed and limitations

Each final cubic walk used 128 uniform starts, 2,000 warmup proposals, then 1,536 retained configurations per chain at stride 14. Local energies use the analytic trace. Paired gains reweight from the spin distribution with the positive gradient cost. Errors use chain means or paired delete-chain jackknives, conditional on the frozen fit. There is no pooling across radii. Local energy and log-amplitude split rank and folded R-hats were below 1.01 and the equilibrium compression panels passed at all six radii. The B weight fraction ranged from 0.291 to 0.976. The separate stricter all-negative uniform stress at scale 0.85 failed everywhere, with 119–142 positive values per 2,048 configurations. These failures and the limited sampling of rare regions prevent an unconditional safety claim.

The largest cubic kinetic discrepancy was 7.54 ± 3.09 at 70. A [second seed](data/repeat70.json) gave 1.22 ± 2.98 and energy −10731.32 ± 0.42. At [90](data/repeat90.json) the second energy was −8505.61 ± 0.34. The headline mean gives the two independent energy estimates equal weight and combines their sampling errors in quadrature. All comparisons are at fixed nodes. A lower variational estimate does not measure remaining nodal error.

[One-thread CPU medians](data/timing.json) across 13 randomized repeats at 90 changed from 333.0 to 239.2 µs per full evaluation (28% less time). Value-only proposals were similar at 16.96 and 17.30 µs. The native implementations differ in how they accumulate derivatives and Fourier sums. This is a measured implementation comparison, not a promised JAX, GPU or end-to-end speedup.

## Reproduce

Run from research/heg-periodic-fields in a disposable checkout with Python, NumPy, SciPy and C++17 with OpenMP. The quick replay restores hash-checked inputs, builds native paths and verifies all eight packaged models. Full replay regenerates fitted weights and samples and needs several GB of working space in the sibling banks directory. Different floating-point backends may produce different Monte Carlo paths. The development Gram caches are for the earlier nonlinear fits. The final projection accumulates its matrix in blocks.

~~~sh
bash unified/replay.sh
bash unified/replay.sh --full
~~~

[Analytic trace](trace.cpp) · [Projection](projection.py) · [Independent confirmations](confirm_spin.py) · [Square tests](check2.py) · [All measurements](data)
