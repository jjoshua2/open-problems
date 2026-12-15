# Many-electron amplitudes along a Gaussian backflow path

**The two-scale state lowered the estimated energy by 4.43 ± 1.83 µHa per electron relative to the [previous tuned Gaussian](../HEG2D-multiscale) on four fresh mixture runs.** All four differences favored the new state. The model keeps the neural weights fixed. It computes a pair field, moves the electrons, then uses the change in that field to set the wavefunction amplitude. Four fitted numbers describe the new amplitude.

The scope is the square HEG2D cell with 26 electrons, 13 per spin, at Γ and rₛ = 50. These are paired research estimates. The architecture was explored adaptively, and the mixed runs sample a reference mixture. Independent scoring of the exported states is pending.

![Paired energy differences for path, width, and amplitude controls](comparison.png)

## Candidate states

Use the [two-scale adapter](evolve/split/state.py) with either [310052](evolve/split/scaled_310052.npz) or [685120](evolve/split/scaled_685120.npz). Both starts are included to avoid choosing a winner based on noisy absolute energies. Each folder also contains the numerical checks. The checkpoint arrays are unchanged copies from the 18-step model. Pair them with the matching state.py, which defines the new physics.

| Fresh mixture runs | Estimated energy, Ha/e | Change from tuned Gaussian, µHa/e |
|---|---:|---:|
| 310052 | −0.01981609 ± 0.00000143 | −2.59 ± 1.19 |
| 685120 | −0.01981912 ± 0.00000160 | −6.26 ± 0.97 |
| Equal weight across starts | −0.01981760 ± 0.00000151 | −4.43 ± 1.83 |

The two checkpoints gave different estimates for the size of the gain. Their scatter sets the pooled uncertainty. The first and second halves gave pooled changes of −4.79 and −4.07 µHa/e. Every per-run leave-one-chain-out comparison remained favorable. The largest rank-normalized split R-hat for the two-scale energy and its paired influence was 1.007. The log density correction reached 1.021, suggesting slower mixing in that observable. The minimum weight fractions were 91.9% for the two-scale state and 68.0% for the tuned reference. The maximum log density normalization residual across mixed samples was 1.71e−13.

| State or control | Change, µHa/e on four mixed runs |
|---|---:|
| [Eight steps, one scale](evolve/path) vs previous tuned Gaussian | −4.17 ± 1.80 |
| [Rounded eight-step rule](evolve/pathRound) vs fitted eight steps | −0.006 ± 0.013 |
| [Twelve steps, narrower kernel](evolve/deep) vs fitted eight steps | +0.352 ± 0.391 |
| Eight steps vs same motion with amplitude refitted only at the start | −12.33 ± 0.46 |
| [Two scales](evolve/split) vs fitted eight steps | −0.262 ± 0.059 |
| Two scales vs earlier 34-coefficient charge model | −6.67 ± 2.08 |

Two other sample groups gave changes of −3.68 ± 0.58 and −3.69 ± 0.75 µHa/e for the two-scale model against the tuned Gaussian. The first group reused six earlier all-triads runs. The second group sampled the tuned Gaussian directly in two new runs. Those direct runs also gave −1.69 ± 0.82 µHa/e for the tuned Gaussian relative to the 34-coefficient charge model. Each group has its own overlap and uncertainty. The four mixed runs used only the tuned, eight-step and twelve-step states to construct the sampling density. We evaluated the two-scale extension on those same draws as a follow-up comparison.

## What the extra term measures

Use the fractional coordinates x of the [18-step state](../HEG2D-geometry), N = 26 and integer image vectors m. Define

    U_b(x) = (2π/N) Σ_ij Σ_m exp(−4π² b |x_i − x_j + m|²) − N/2
    g_b(x) = ∇U_b(x) / (192π² b)
    x_{j+1} = x_j + 1.5 g_2(x_j)        j = 0,…,7
    M_b = (1/7) Σ_{j=1}^7 U_b(x_j)
    log |ψ(x_8)| = log |ψ_18(x_0)| − 2 Σ_b [a_b U_b(x_0) + c_b M_b]

The sign is inherited at the inverse point x₀. The determinant enters the sampling density. The wavefunction itself has no determinant factor. The two-scale variant uses b = 1 and 2 in the amplitude and only b = 2 for motion. The e-folding lengths are 1.44 and 1.02 times the Wigner-Seitz radius in this cell. The fitted coefficients are in [split.json](evolve/split.json), ordered a₁, a₂, c₁, c₂.

The single-scale fit gives a₂ = −6.891 and c₂ = 7.893. Rounding gives a particularly simple expression for the amplitude correction,

    −2 [U_2(x_0) + 8 (M_2 − U_2(x_0))].

Here is why this matters. To first order in the step size, M₂ − U₂ is 6 ∇U₂ · g₂ at the initial point. The factor 6 is the mean of the first seven positive step indices times 1.5. This is proportional to the squared norm of the Gaussian field gradient. Each electron's gradient is a sum over neighbors. Squaring it gives pair terms and cross terms involving two different neighbors, sensitive to the angle between them. This is an explicit three-electron contribution using only a radial kernel. The finite trajectory also captures higher orders. This expansion motivates the controls below. It does not establish that the coefficients must be integers or that the kernel is universal.

## Which changes mattered?

All entries are paired energy changes in µHa per electron. Negative favors the first model. The six earlier runs were reused during development. The two new direct runs sampled the previous tuned state. The four mixture runs check the main comparisons separately.

| Comparison | Six earlier runs | Two direct runs |
|---|---:|---:|
| Eight steps vs previous tuned Gaussian | −3.501 ± 0.583 | −3.493 ± 0.763 |
| Eight steps vs same motion with refitted initial amplitude only | −12.394 ± 0.361 | −12.727 ± 0.527 |
| Integer coefficients vs fitted eight steps | +0.014 ± 0.018 | +0.006 ± 0.015 |
| Replace M₂ − U₂ by the leading gradient square, refit vs eight steps | +0.282 ± 0.048 | +0.232 ± 0.043 |
| Add a separate gradient square and refit vs eight steps | +0.031 ± 0.009 | +0.022 ± 0.009 |
| Path amplitude with unchanged coordinates vs 18-step state | −0.015 ± 0.015 | +0.014 ± 0.041 |
| Two amplitude scales vs one at the same motion | −0.177 ± 0.039 | −0.198 ± 0.056 |

The fixed-coordinate control still computes the internal path and refits its amplitude. It leaves the 18-step nodes fixed. Its result does not isolate a pure nodal energy, since coordinate motion also changes amplitude. Together the controls suggest the gain depends on combining displacement with a compensating many-electron amplitude. The fitted three-body truncation recovers most of that compensation. It leaves a small measurable cost.

Separately, holding b = 1, total displacement coefficient 3 and a refitted initial-only amplitude, the changes from the previous tuned Gaussian were −0.062 ± 0.007, 0.000 ± 0.0001, +0.065 ± 0.007 and +0.099 ± 0.010 for 2, 3, 6 and 12 steps. These use 644011–12 and 643751–52. The three-step fit differs slightly through regularization. The earlier apparent optimum at three steps mixed together depth and total displacement. The 12-step model called deep below also changes the width and total displacement, so it is a separate experiment.

## Fitting and evaluation

Training used only 642817–20, with two runs for each neural checkpoint. The initial screens in [first.log](evolve/first.log) and [search.log](evolve/search.log) used every tenth and eighth configuration respectively. Columns give widths, per-step coefficients, depth, path flag, fitted amplitudes, mean held-out difference, four held-out differences and, in the second screen, minimum weight fraction. The four full training sets then determined the frozen amplitude coefficients. We explored several choices of width, depth, step size and amplitude basis. Leave-one-run-out estimates are selection diagnostics. No multiplicity adjustment was applied.

For fixed motion the log importance weight is linear and the integrated kinetic estimator is quadratic in the amplitude parameters a. For each observation we store l, F, e, h and Q such that

    log w = l + F a
    E = e + h a + aᵀ Q a.

The fit minimizes the mean of four separately normalized energy estimates plus 0.001 ‖a‖² in µHa/e. The gradient includes both the derivative of E and its weighted covariance with F. At each step with Jacobian A, we add the local log-amplitude gradients to the corresponding covectors before applying A⁻ᵀ, and carry the integration-by-parts vector v forward by A. The log-volume derivative is tr(A⁻¹ D_v A). Each insertion contributes its own −2 v·∇C kinetic cross term. See [evolve.py](evolve.py) and the earlier [geometry derivation](../HEG2D-geometry). These are integrated energy estimators. Individual observations are unsuitable as local-energy samples for a variance calculation.

Each new run starts 24 independent random chains. After 600 burn-in proposals, keep every second proposal for 400 observations per chain. A proposal applies two identical reversible sequences of 5 position moves, 8 spin exchanges and 5 position moves. Two successive Metropolis tests correct the reference proposal first to the all-triads state and then to the target in the common reference coordinates. Rejected states remain in the series. The direct runs use the tuned Gaussian density. The mixture uses the sum of the tuned, eight-step and twelve-step pullback densities with fixed log offsets estimated on training samples. The two-scale amplitude is evaluated by reweighting. Approximate offsets affect the sampling proportions but cancel in normalized estimates when the actual mixture density is divided out. Replay verifies that the three adjusted density ratios sum to one at every mixed observation and that the direct target has unit weight.

Uncertainties use paired normalized-weight influences. We take the largest standard error from chain means, a delete-one-chain jackknife and blocks of 20, 50, 100 and 200 observations. Equal-weight pooling within each checkpoint and then across the two checkpoints uses the larger of propagated errors and empirical scatter at each level. Weight fractions are (Σw)²/(n Σw²), before accounting for autocorrelation. Half-chain means and rank-normalized folded split diagnostics are in [summary.json](evolve/summary.json). These checks cannot exclude slow modes, shared bias, or errors in the common estimator.

The ideal periodic Gaussian has a displacement Jacobian norm bounded by the square-orbit sum Σ_{±q} |q|² exp(−|q|²/(4b))/(48 b²), taking one of each ± pair. Square averaging halves the raw directional bound. Including the factor 1.5 gives about 0.7854 for the exported widths, below one. The inverse adapter uses fixed-point iteration and implicit derivatives. Real-space calculations keep the nearest image and offsets −1, 0, 1 in each direction. The C++ evaluation also drops terms with exponent below −45 and omits constant nonzero self images. Tests against Fourier sums through component 25 account for that constant. Over six widths on five training points, maximum discrepancies were below 3e−14 in U and 6e−18 in g. Each adapter was tested for exchange sign, translation, periodicity, axis swap, forward coordinates, log amplitudes and gradients, and the kinetic term via separate forward and inverse derivative calculations on one point per checkpoint.

## Reproduce the results

For a quick replay run from this folder with the neighboring packages in place. Requires NumPy and SciPy, plus Matplotlib for the figure. The first script refits the amplitudes from the deposited linear and quadratic statistics and verifies the mixture offsets. The second recomputes the reported comparisons and diagnostics from per-chain series.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
sha256sum -c --quiet SHA256SUMS
python verify_evolve.py
python replay_evolve.py
python plot_evolve.py
```

For full regeneration, follow the [previous package](../HEG2D-multiscale) through preparation of the earlier base caches in a disposable copy. Overlay this folder last. Use the same x64 Linux environment with fork-based pools. Keep the frozen coefficients and offsets with the supplied samples. If changing them, regenerate the samples and remove the stale summary in the disposable copy. The following uses the shipped raw draws. To repeat sampling too, run the two commented commands before preparation. Values can vary with hardware and compiled libraries.

```sh
source ./env.sh
g++ -O3 -march=native -ffast-math -shared -fPIC scaled.cpp -o evolve/scaled.so
g++ -O3 -march=native -ffast-math -shared -fPIC direct_weight.cpp -o evolve/weight.so
g++ -O3 -march=native -ffast-math -shared -fPIC mixture.cpp scaled.cpp -o evolve/blend.so
python test_evolve.py
python evolve.py
python sweep.py
python fit_evolve.py
python offset.py
# python target_sample.py
# python sample_blend.py 0 644131 644132 644251 644252
python prep_evolve.py
python cache_evolve.py
python eval_evolve.py
python compare_evolve.py prior path deep split soft
python ablate_evolve.py
python compare_evolve.py 644011,644012,643751,643752 d2 d3 d6 d12
bash run_evolve.sh 644131 644132 644251 644252
python compare_evolve.py 644131,644132,644251,644252 split
python export_evolve.py
python export_split_evolve.py
for tag in path pathRound deep split; do python check_evolve.py "$tag"; done
python verify_evolve.py
python replay_evolve.py
python plot_evolve.py
```

The next stringent check is a longer independent evaluation sampling the two-scale state itself on both starts, with a local kinetic-energy estimator. The branch contains experimental adapters and data only. The submitted PR is separate. New code is Apache-2.0.
