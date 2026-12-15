# Can the Hamiltonian predict the pair amplitude?

**The old displacement-square coefficient predicts the scale of a useful Coulomb correction.** In the additional layer we can replace six fitted pair coefficients by a softened version of the physical interaction. At eight steps this lowered the energy estimate in all four fresh runs compared with the original eight-step formula, by **1.059 ± 0.461 µHa per electron**. The advantage over the five-step Coulomb state is unresolved. I would keep the compact state as the benchmark and use the [five-step Coulomb adapter](laws/coulomb4_5) as the next trial. The [eight-step version](laws/coulomb4_8) is a depth control.

The previous [full5](../HEG2D-trail/path/full5) gain over compact was 2.767 ± 0.997 on archived compact draws. The new paired estimate is **0.609 ± 1.376**. The two direct full5 runs disagree on the sign. The fresh data do not confirm the magnitude of the earlier improvement. No independent verifier result is claimed.

![Replacing the pair term at fixed depth compared with increasing depth](comparison.png)

## The equation and what it assumes

Use the same square 26-electron cell with 13 electrons per spin, Γ boundaries, rₛ = 50 and box length L = 50√(26π) bohr. The extra map repeats the frozen dimensionless field D in fractional coordinates. Each step has h = 0.2 and t = nh. The old log-amplitude increment is t(P − κ‖D‖²) at the initial point x, with κ = 4096 × 1.3140393646742752 and P a fitted sum of six Gaussian pair functions. The new rule is

$$
x_{j+1}=x_j+hD(x_j),\qquad
A(x)=-t\left[\tau V_{\ell}(Lx)+\frac{L^2}{2\tau}\sum_i |D_i(x)|^2\right],
\qquad \tau=\frac{L^2}{2\kappa}=18.9698943\ \mathrm{Ha}^{-1}.
$$

Here V is the **total** periodic Coulomb energy up to an additive constant. The exported trials replace the nearest-image 1/r singularity by erf(r/ℓ)/r with ℓ = 4√τ in atomic units. All other Ewald contributions are retained. This softening is a choice. We tested the bare potential and widths 2, 4, 6, 8, 10 and 12 times √τ. It changes the trial amplitude only. All energies use the original Coulomb Hamiltonian. The original compact model underneath the extra layer still contains fitted pair coefficients.

For H = −Δ/2 + V, the free imaginary-time kernel has exponent −‖R−R′‖²/(2s). The simplest short-time splitting multiplies it by exp(−sV) at one endpoint. Put s = tτ and approximate the displacement by tLD(x). The free exponent becomes −tL²‖D(x)‖²/(2τ). Matching the old κ now predicts the coefficient of V with no new fit. This explains how a negative square linear in t can arise. It assumes that one representative displacement stands in for an integral, that the field can be frozen, and that the endpoints are treated asymmetrically. The determinant, nodes and fluctuations of the full propagator are not recovered by this substitution. The recovered time is effective. It is not a proof of imaginary-time projection.

A separate regression of the old P on the bare potential gives τ = 18.30–18.64 on the archived runs, within 4% of the square-based prediction. Correlations were 0.939–0.948. Reweighting the fresh draws to the compact measure gives τ = 17.69–18.40 and correlations 0.927–0.943. See [covariances](laws/profile.json). Both terms came from a joint historical fit, so this is a consistency check. A new density or particle count would be a stronger test.

## Known results and distinctions

- [Holzmann et al. (2003), Eqs. 14–19, 23–25](https://arxiv.org/abs/cond-mat/0304165) relate a backflow potential to a three-body polarization potential using a characteristic time. Their negative square in the effective potential enters with a positive sign in log amplitude. Our negative displacement cost comes from evaluating the free kernel between distinct endpoints. Completing a square in an integral and retaining the cost at one displacement are different operations.
- [Taddei et al., Eqs. 2–4](https://arxiv.org/abs/1501.02199) accumulate pair and squared vector correlations on iterated coordinates. [Ruggeri et al.](https://doi.org/10.1103/PhysRevLett.120.205302) develop the nonlinear network interpretation. [Holzmann's lecture notes, Eqs. 42–49](https://vaqum2020.sciencesconf.org/data/pages/Holzmann_2.pdf) connect a short-time convolution with backflow. Reusing a single frozen field and evaluating its amplitude only once are restrictions tested here.
- [Militzer](https://arxiv.org/abs/0904.4282) treats periodic Coulomb pair density matrices, including off-diagonal terms. The simple error-function core here is a regularizer. It is not an exact two-dimensional pair action.
- [Xie, Zhang and Wang, Eq. 8](https://arxiv.org/abs/2201.03156) include a Jacobian for orthonormality in a finite-temperature canonical transformation. In our forward map the corresponding amplitude is −½ log det J. The change-of-variables factor in the sampling weights is mandatory even when that amplitude is absent.
- [Chin, Eq. 5.6](https://arxiv.org/abs/cond-mat/0312021) analyzes the Takahashi–Imada double commutator. With unit mass, [V,[T,V]] = ∑ᵢ‖∇ᵢV‖². We tested the diagonal coefficient as a trial feature. The trace result does not confer fourth-order accuracy on this wavefunction.
- [Hyvärinen (2005)](https://www.jmlr.org/papers/v6/hyvarinen05a.html) gives the score-matching principle used in the displacement diagnostic below. We make no priority claim for the individual ingredients.

## What the fresh runs say

These are paired differences in µHa per electron. Negative favors the first state. Each column uses its own paired error estimate. A displayed uncertainty is approximately one standard error.

| Contrast | Two direct runs | Two mixture runs | Four fresh runs |
|---|---:|---:|---:|
| Original five-step repeat − compact | −1.134 ± 2.990 | −0.083 ± 1.418 | −0.609 ± 1.376 |
| Coulomb 5 − compact | −1.644 ± 3.234 | −0.187 ± 1.419 | −0.915 ± 1.571 |
| Coulomb 5 − original 5 | −0.510 ± 0.245 | −0.104 ± 0.233 | −0.307 ± 0.236 |
| Coulomb 8 − original 8 | −1.618 ± 0.485 | −0.500 ± 0.363 | −1.059 ± 0.461 |
| Coulomb 8 − Coulomb 5 | −0.909 ± 1.223 | +1.131 ± 0.910 | +0.111 ± 0.901 |

The extra benefit of switching formulas at eight steps rather than five was 0.752 ± 0.255 after accounting for covariance. The four individual benefits were 1.35, 0.87, 0.52 and 0.27. At 12 steps the same-depth benefit reached 2.808 ± 1.023, yet the 12-step Coulomb state was **higher** than original full5 by 2.469 ± 2.521. The original formula deteriorates faster. This is why the left panel alone cannot justify increasing depth.

### Controls at fixed nodes

| Change, five steps unless stated | Fresh paired Δ |
|---|---:|
| Evaluate V at the final point instead of the initial one, ℓ = 2√τ for both | +0.445 ± 0.078 |
| Same endpoint test at eight steps | +0.777 ± 0.241 |
| Remove the displacement cost from the 2√τ trial | +16.310 ± 0.771 |
| Flip the sign of that cost | +84.775 ± 3.259 |
| Add −½ log det J to original full5 | +0.668 ± 0.197 |
| Use the actual endpoint displacement cost in original full5 | +0.106 ± 0.063 |
| Integrate the squared speed in original full5 | +0.111 ± 0.064 |
| Change smoothing from 4√τ to 6√τ | −0.049 ± 0.081 |
| Add the softened force-square correction to Coulomb 5 | +0.001 ± 0.001 |

The positive-sign trial had poor overlap, so its magnitude is particularly uncertain. The force control adds −tτ³‖∇Vℓ‖²/24 using the initial softened potential. The potential Hessian-vector product is a centered difference. The corrections with fitted rates in [fit.json](laws/fit.json) use the four archived compact runs only. The one-clock control holds the smoothing width fixed and changes the two coefficients reciprocally. At five steps it preferred a 4.2% longer time on the archived data and changed the fresh estimate by −0.014 ± 0.041 relative to the 4√τ rule.

## Predicting the displacement from samples

For the six gradient fields gᵢ, set Gᵢⱼ = ⟨gᵢ·gⱼ⟩ under the compact density. The least-squares projection of −(τ/L²)∇log|Ψ| onto these fields obeys

$$
G p=\frac{\tau}{2L^2}\langle\operatorname{div}g\rangle.
$$

Integration by parts on the torus gives the factor ½ because the density is |Ψ|². The right side requires only positions. [Projection results](laws/projection.json) give a G-metric cosine of 0.977 with the old learned field and an RMS magnitude ratio of 0.684. Using the actual wavefunction gradient gives 0.975 and 0.678. The direction agrees much better than the scale. Along the learned direction the corresponding time is about 28.37, versus 18.97 from the amplitude. This discrepancy argues against identifying the learned velocity exactly with the projected score.

With the 4√τ amplitude, eight steps of size 0.125 and t = 1, replacing the field by this projection gave +0.400 ± 0.805. Rescaling its RMS to match the learned field gave −0.022 ± 0.743. At t = 1.5 the rescaled result was +0.274 ± 1.074. We have no resolved improvement. Projection still requires samples from the compact state and the same six widths. It does not eliminate training of the reference.

## Sampling, limitations and independent checks

The [summary](laws/summary.json) separates four archived compact-state runs (646311–646314) and four fresh runs. Seeds 647011 and 647012 sample full5 directly in reference coordinates. Seeds 647113 and 647114 target a mixture proportional to compact density plus exp(25.57) times full5 density in the common coordinates. The constant balances the two using archived log normalizations. Each pair alternates checkpoints 310052 and 685120. The new runs used 96 independently initialized chains, 1,600 warm-up outer iterations each, then 400 retained states per chain, thinning by two. The forward and sampler log densities agree within 4.3 × 10⁻¹³. The new Coulomb states were evaluated by reweighting. None was sampled directly.

The direct full5 runs had last-stage acceptance per outer iteration of 14%. The mixture runs reached 19–21%. Rank and folded split diagnostics reached 1.053 for full5 energy and 1.075 for the sampler correction. The lowest weight fractions were 0.403 for compact, 0.863 for Coulomb 5 and 0.586 for Coulomb 8, before autocorrelation. The two direct runs had lower compact overlap. These slow modes warrant better proposals and longer chains. A contrast uses the maximum of the chain influence error, chain jackknife and blocks of 20, 50, 100 and 200 observations. Pool runs by checkpoint first, then pool checkpoints, taking the larger of propagated uncertainty or scatter of component means at each stage. The sweep is exploratory, includes choices made during sampling and has no multiple-testing correction. Errors do not cover systematic bias.

Full5's integrated estimate was −19824.622 ± 1.692 on the four fresh runs. Coulomb 5 gave −19824.929 ± 1.715 and compact gave −19824.013 ± 1.752. Use the paired contrasts above when comparing them. Neither the direct nor the mixture estimates establish a new benchmark.

- [Numerical checks](laws/checks.json) use a separate input-coordinate Jacobian calculation, directional derivatives, finite differences of all 52 coordinates and direct Ewald evaluation on 16 inputs at two depths. The largest discrepancy among the integrated energy, linear and quadratic response terms was below 1.7 × 10⁻⁷ in the working energy units.
- Both exports were checked against forward evaluation, like-spin exchange, torus translations, wrapping and axis interchange. The maximum absolute gradient discrepancy was below 4.8 × 10⁻¹². A smooth-input inverse-map kinetic check agreed within 2.1 × 10⁻¹⁸ Ha/e.
- [Pointwise diagnostic](point_laws.py) uses the original full5 inverse adapter on retained index 50 of every direct chain. A full automatic Hessian sweep was too slow. We instead evaluated signed wavefunctions at ±0.08 and ±0.04 bohr along each axis, then extrapolated the Laplacian. The maximum final extrapolation adjustment was 0.0011 µHa/e. The first point differed from an automatic Hessian by 0.00009 µHa/e. The pointwise and integrated estimators agree only in expectation. The mean pointwise minus integrated difference across 48 independent chains was +14.80 ± 8.66 µHa/e (chain SEM). The second checkpoint alone gave +25.77 ± 10.74. This small diagnostic cannot validate sub-µHa/e accuracy. A larger, balanced pointwise comparison should precede any score claim.

The immediate next test is a direct Coulomb 5 run with improved structural mixing and a compact/Coulomb 5 bridge. Keep the five-step field fixed. The largest remaining uncertainty is the improvement over compact.

## Replay

Run here with the sibling HEG2D-trail directory. Python, NumPy and SciPy suffice. Matplotlib is optional.

```bash
sha256sum -c --quiet SHA256SUMS
python replay_laws.py
python plot_laws.py
```

The full calculation uses a disposable copy of the [HEG2D-trail overlay](../HEG2D-trail) with compiled dependencies, its physical compact draws, and the previous path/full5 adapter. Copy this package into that working directory last. Use the same Linux, NumPy, SciPy, Numba and x64 JAX environment. Do not overwrite deposited samples when reproducing existing numbers. The optional sampler creates new draws that may differ across builds. All code follows the upstream Apache-2.0 license.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=7
export JAX_ENABLE_X64=1 JAX_PLATFORMS=cpu
g++ -O3 -march=native -ffast-math -shared -fPIC laws_density.cpp scaled.cpp -o laws/target.so
g++ -O3 -march=native -shared -fPIC laws.cpp -o laws/laws.so
# python sample_laws.py
python prep_laws.py 647011 647012 647113 647114
python laws.py
python check_laws.py
python profile_laws.py
python projection.py
python drift_laws.py
python fit_laws.py
python core_laws.py
python verify_laws.py 5 8
python point_laws.py
python replay_laws.py
```
