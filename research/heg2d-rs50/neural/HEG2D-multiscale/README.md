# A Gaussian charge correction for the square 26-electron cell

**The new real-space correction lowered the energy estimate by 1.907 ± 0.310 µHa/electron on six new runs** relative to the [previous 34-coefficient charge model](../HEG2D-spin-charge). Across those and twelve earlier runs the difference was −2.347 ± 0.188. The new model replaces that final layer. It preserves the neural weights and the preceding [18-step state](../HEG2D-geometry).

The same Gaussian of electron separation determines both the change in coordinates and the log amplitude. Its width, displacement scale and three-step depth came from exploring the Fourier models. Once those choices were fixed we optimized just one amplitude multiplier. The architecture has been tested only on HEG2D/square_26_P_13_13_50 at Gamma. These are correlated-sampling research estimates. No official score is available for this state.

![Paired changes by architecture and on six fresh runs](compare.png)

## Candidate for independent verification

Use [response2/tuned/state.py](response2/tuned/state.py) with [scaled_310052.npz](response2/tuned/scaled_310052.npz) first and [scaled_685120.npz](response2/tuned/scaled_685120.npz) as the second start. The adapter implements the new physics. The NPZs are byte-for-byte copies of the 18-step checkpoints. Using the old adapter would silently evaluate the old state. The 310052 choice is retrospective.

| Starting checkpoint | Previous charge model, Ha/e | Tuned Gaussian, Ha/e | Paired ΔE, µHa/e |
|---|---:|---:|---:|
| 310052 | −0.01981243 ± 0.00000048 | −0.01981463 ± 0.00000048 | −2.205 ± 0.234 |
| 685120 | −0.01981128 ± 0.00000057 | −0.01981377 ± 0.00000049 | −2.488 ± 0.294 |

These absolute energies use the same evaluation set for both models. More data changed the estimate for the previous model. Relative to the 18-step state the pooled paired change was −3.586 ± 0.233 µHa/e. Relative to the earlier eight-shell spin state it was −6.481 ± 0.225. The PR #15 submission is separate.

## From density modes to one function of separation

Use fractional box coordinates x and normalized density ρ(q) = Σ_j exp(2πi q·x_j)/√N with integer q. Let U be the sum over one representative of each nonzero ±q pair of exp(−|q|²/4) |ρ(q)|². Poisson summation gives the equivalent periodic real-space expression

    U(x) = (2π/N) Σ_ij Σ_m exp(−4π² |x_i − x_j + m|²) − N/2

where m ranges over integer image vectors. Starting with x₀ in the physical coordinates of the 18-step state, use

    x_{j+1} = x_j + ∇U(x_j)/(192π²)     for j = 0, 1, 2
    ψ_new(x₃) = ψ_18(x₀) exp[−2 α U(x₀)].

The tuned value is α = 1.1156349583. A constant in U affects only normalization. The real-space implementation uses the minimum-image separation and offsets −1, 0 and 1 in both directions. Every omitted image has at least one component at distance ≥1.5. The nearest omitted Gaussian factor is at most exp(−9π²). On six training points the real-space calculation agreed with a Fourier sum through component 13 to within 1.6e−14 for U and 4e−18 for the displacement. The Gaussian falls to 1/e at box length divided by 2π. That is about 1.44 times the Wigner-Seitz radius here. This length scale is specific to this cell and has yet to be tested for transfer.

For the infinite periodic kernel the per-step Hessian bound for the displacement is Σ_{±q} |q|² exp(−|q|²/4)/48, taking each ± pair once. It is below 0.524. This follows from the orbit bound in the preceding study and gives a contractive inverse for the ideal series. The finite-image code approximates this map to floating-point accuracy. The JAX adapter solves each inverse and differentiates implicitly. The direct three-step coordinate transform and the amplitude term share U. The amplitude is evaluated once at the initial coordinates.

## What changed in the search

We measured energy gradients, Hessians, log-weight covariances, structure factors and gradient inner products for 38 charge and 38 spin powers through |q|² = 80. We repeated the measurement after the previous charge layer to test a second response fitted in the new coordinates. We used the four original training ensembles, ranking choices by leave-one-ensemble-out quadratic energy and checking several finite trajectories. The larger fits and the smaller physical restrictions used the same data.

For each symmetry orbit m let F_m be the mean power, D_mm = |2πq_m|², C = Cov(F) and K_ij = ⟨∇F_i·∇F_j⟩. A displacement Σ p_m ∇F_m/D_mm together with a log amplitude a·F changes the mean powers to first order by

    δ⟨F⟩ = K D⁻¹ p + 2 C (a − p).

The first term transports the observable. The second comes from the normalized weight, using ΔF_m = −2D_mm(F_m−1). Enforcing zero first-order change gives

    a = [I − ½ C⁻¹ K D⁻¹] p.

This couples the modes through measured matrices. We also tested the earlier independent-mode rule, a = (1−1/S)p, and solved for amplitudes that preserve all 17 training means after the finite coordinate map. The finite solution matched within 2.4e−15 on the training means. Across evaluation runs, the average maximum relative mismatch was 1.70% for that solution and 1.61% for the linear constraint. Exact matching on training data did not improve that diagnostic. Reoptimizing amplitude for energy at the same displacement lowered energy by 0.186 ± 0.027 µHa/e relative to the finite matching rule.

A different restriction worked better. With t = |q|²/4 and g the number of ± pairs in an orbit, we tied all 17 orbit amplitudes to g exp(−t) and the displacements to g t exp(−t). The two fitted constants were −1.95315 and 0.23672. Rounding these to −2 and 1/4 gave the kernel above, initially truncated to |q|² ≤ 32. Extending this to all frequencies using the real-space expression changed energy by only +0.0011 ± 0.0026 µHa/e. The Poisson transformation is an identity. The choice of a Gaussian and its constants is empirical.

## Comparisons

All entries are paired changes relative to the previous charge model, in µHa per electron, with estimated standard errors. Lower is better. The right column includes the six new runs.

| Change | Six new runs | All 18 |
|---|---:|---:|
| Repeat prior displacement twice, double its starting amplitude | −0.408 ± 0.122 | −0.461 ± 0.057 |
| 17 charge modes with independent-mode rule | −1.132 ± 0.177 | −1.260 ± 0.104 |
| 17 modes with coupled rule | −1.312 ± 0.283 | −1.518 ± 0.134 |
| 38 modes with coupled rule | −0.888 ± 0.382 | −1.146 ± 0.159 |
| Recompute coupled response after the prior charge layer | −1.466 ± 0.327 | −1.684 ± 0.144 |
| Exact finite training power match | −1.378 ± 0.243 | −1.590 ± 0.140 |
| Refit amplitude for energy at the same displacement | −1.553 ± 0.282 | −1.776 ± 0.141 |
| 34 free coefficients, weaker damping and three steps | −1.495 ± 0.341 | −1.729 ± 0.145 |
| Eight radial charge coefficients | −1.752 ± 0.362 | −2.181 ± 0.197 |
| Radial charge and spin fit | −1.585 ± 0.312 | −1.986 ± 0.183 |
| Two radial charge coefficients | −1.764 ± 0.270 | −2.157 ± 0.170 |
| Real-space Gaussian, α = 1 | −1.680 ± 0.280 | −2.090 ± 0.176 |
| **Real-space Gaussian, tuned α** | **−1.907 ± 0.310** | **−2.347 ± 0.188** |

The eight-coefficient model uses cubic polynomials multiplying the two radial profiles. The spin extension adds two terms per profile and uses a different selected damping level. The tuned model improved on the unrestricted 34-coefficient refit by 0.618 ± 0.114 pooled and 0.412 ± 0.217 on new runs. Its difference from the eight-coefficient model was −0.166 ± 0.128 pooled. The data leave that ordering uncertain.

At α = 1, two, three, four and five shared steps with amplitude scaled proportionally gave pooled changes of −1.634, −2.090, −1.786 and −0.623 µHa/e. The α fit used the training data at three steps. We reconstructed the exact dependence on α using measurements at 0.95, 1 and 1.05. At fixed displacement the log weight is linear and the integrated energy per observation is quadratic before normalization. All four leave-one-ensemble-out training comparisons favored tuning. [tune.json](response2/tune.json) records the scalar fits.

## Data and uncertainty

- The four training seeds were 642817–642820. Twelve previously used evaluation seeds supplied the archive. Four new seeds 643511–643512 and 643631–643632 were used to compare response models. Two more, 643751–643752, were held back for the radial comparison. The real-space calculation and scalar tuning were follow-ups prompted by the comparisons. The scalar used only training data. No set is a blinded, independent test of the entire adaptive search.
- The tuned estimate versus the previous charge model was −2.567 ± 0.307 on the archive, −2.104 ± 0.397 on the first four new runs and −1.511 ± 0.495 on the last pair. The 18 individual differences ranged from −3.824 to −1.148. All 36 half-run differences and all leave-one-chain-out changes were negative.
- There are 172,800 retained configurations from 432 chains, including 57,600 new points. Each chain used 1,000 discarded blocks and 400 retained points at stride three. The sampling target is still the earlier full-amplitude state. We evaluate the later states by correlated sampling with the full Jacobian and the same integration-by-parts kinetic estimator. Minimum weight overlap for the tuned model was 0.618. Maximum folded rank-normalized split R-hat was 1.0204 for log weights, 1.0100 for energy and 1.0029 for paired influence. The weight diagnostic warrants a direct sampling check.
- Per-seed error estimates use the maximum of chain influence, chain jackknife and block standard errors at lengths 20, 50, 100 and 200. We pool repeats for each starting checkpoint, then combine the two with equal weights, using the larger of empirical and propagated standard errors at each stage. These uncertainties omit model selection, shared sampling bias and possible incomplete equilibration.
- [Direct audit](response2/audit.json) recalculated 99 configurations from each run with the original Ewald routine and direct matrix solves. The largest difference from the reconstructed tuned estimator was below 5e−11 µHa/e. This checks the computation on the same draws. [JAX checks](response2/tuned/checks.json) compare exchange signs, wrapping, translation, axis swap, forward coordinates, log amplitudes, a gradient and kinetic energy for both starts. The checks cover eight configurations per start for symmetry and one per start for derivatives. [Full results](response2/summary.json) include the paired contrasts, overlap, diagnostics and both starting checkpoints.

## Reproduce

With NumPy, SciPy and the adjacent packages present, run from this directory. The final plot command additionally uses Matplotlib.

```sh
sha256sum -c SHA256SUMS
python verify_multi.py
python tune_replay.py
python replay_multi.py
python plot_response.py
```

To regenerate the measurements, use a disposable copy of the neural directory. Overlay HEG2D-triads, HEG2D-wave-backflow, HEG2D-joint-wave, HEG2D-geometry, HEG2D-spin-charge and this package in that order. Use the earlier pinned environment on Linux with fork-based process pools. The deposited trajectories suffice. Optionally run sample_multi.py before prep_multi.py to regenerate the six new trajectories. Remove the old summary and tune JSON in the disposable copy if replacing the observations.

```sh
source ./env.sh
for spec in orbit_hessian:flow/orbit trace_gradient:geometry/trace spin_hessian:signed/spin multi_kernel:response2/kernel grid:response2/grid gaussian:response2/gauss; do
  g++ -O3 -ffast-math -march=native -shared -fPIC "${spec%:*}.cpp" -o "${spec#*:}.so"
done
python prepare_flow.py
python prepare_flow.py new
python prep_combined.py
python prep_geometry.py
python prep_signed.py
python cache_signed.py all
python prep_multi.py
python cache_multi.py all
python bridge_multi.py
python grid.py
python multi.py
python fit_multi.py full next
python metric_multi.py
python design_multi.py full next
python screen_multi.py
python radial_multi.py
python shape_multi.py
python match_multi.py
python eval_multi.py all
python eval_radial.py all
python gaussian_multi.py all
python tune_gauss.py
python audit_gauss.py
python export_multi.py
python export_gauss.py
python export_tuned.py
python check_multi.py
python check_gauss.py
python check_tuned.py
python verify_multi.py
python replay_multi.py
```

The three adapters in response2/states, response2/real and response2/tuned implement different functions. Keep each with its own checkpoints. New code is Apache-2.0.
