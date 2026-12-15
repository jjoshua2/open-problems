# Charge-wave backflow at 18 steps and the Jacobian test

**The 18-step model lowered the energy by 0.243 ± 0.085 µHa/electron relative to the [12-step joint fit](../HEG2D-joint-wave).** It repeats the same learned displacement six more times and scales the associated log amplitude by 1.5. It has the same trainable parameter count, with more work per evaluation. All eight seed estimates favored 18 steps. The difference between 18 and 24 was unresolved.

**Candidate for direct verification** — use [steps18/state.py](geometry/steps18/state.py) with [scaled_310052.npz](geometry/steps18/scaled_310052.npz) and use [scaled_685120.npz](geometry/steps18/scaled_685120.npz) as a second start. The first had the lower central estimate, so that selection is retrospective. Pair every checkpoint with its own directory's adapter. The iteration count is compiled into the adapter. [The 24-step directory](geometry/steps24) is a comparison.

These are research estimates for HEG2D/square_26_P_13_13_50. The chains target the frozen full-amplitude reference. All charge-wave coordinate changes use correlated sampling, including the [previous joint state](../HEG2D-joint-wave). No independent leaderboard verifier score is claimed. PR #15 uses a different model.

## Does coordinate geometry predict the amplitude?

Let x denote fractional physical coordinates after the earlier spin map, T the new charge displacement, L = log det DT, and F the same twelve square-symmetrized charge triples from [wave backflow](../HEG2D-wave-backflow). Define the signed wavefunction by

    psi_new(T(x)) = psi_base(x) exp(C(x)).

We kept T fixed at the joint model's 12-step displacement. The bare control has C = 0. The probability-preserving amplitude C = −L/2 gives an exactly constant importance weight. It raised the energy. Reversing the sign helped, but the learned amplitude performed better. Probability transport and energy minimization impose different conditions.

| Amplitude at fixed 12-step T | Fresh ΔE versus bare | Four-seed ΔE versus bare |
|---|---:|---:|
| Probability-preserving −L/2 | +1.482 ± 0.072 | +1.476 ± 0.054 |
| Opposite sign +L/2 | −0.249 ± 0.073 | −0.249 ± 0.054 |
| Three-wave rule with no new fit | −0.355 ± 0.086 | −0.329 ± 0.059 |
| Learned joint amplitude | −0.450 ± 0.082 | −0.427 ± 0.044 |

The three-wave rule is C = −sum_m p_m F_m / sqrt(26), where p is the existing joint displacement vector. The displacement field is sum_m p_m grad F_m / B_m, with B_m = sqrt(26) times half the sum of the three squared angular wave numbers. In half its divergence, the terms where both derivatives hit a single density factor give exactly this rule. The derivatives hitting different factors give additional pair powers. Dropping the latter retained about 77% of the learned gain on these four runs. The fitted p had already been trained with amplitude coefficients. This is a compression test on one cell, not an independently derived universal law.

[All geometry comparisons](geometry/summary.json) include the full first-order divergence, an exploratory shape factor 1 − 12 |k×l|²/(|k|²+|l|²+|k+l|²)², scalar fits and second-order amplitude refits for twelve triples alone or with seventeen charge powers. The 29-term refit changed the energy by −0.029 ± 0.029 µHa/e versus the joint state. No clear extra gain was established.

## How many shared steps?

The elementary update is the same at every depth. With n steps and r = n/12, the scaled model sets C = r a·F using the joint amplitude a. The fixed model leaves C unchanged. The increment model uses C = a·F − (r−1) p·F / sqrt(26). The tied control uses the three-wave rule for the entire amplitude, with p scaled by r. The free18 control uses the unconstrained regularized joint response solution, split into 18 steps. Its per-step contraction bound is below 0.48. The scaled model's bound is unchanged from the 12-step fit.

| First minus second, µHa/e | Fresh pair | Earlier pair | Four additional archived seeds | All eight |
|---|---:|---:|---:|---:|
| Scaled 18 minus joint 12 | −0.284 ± 0.165 | −0.242 ± 0.109 | −0.223 ± 0.074 | −0.243 ± 0.085 |
| Scaled 18 minus fixed 18 | −0.153 ± 0.044 | −0.138 ± 0.032 | −0.152 ± 0.021 | −0.149 ± 0.015 |
| Increment 18 minus scaled 18 | −0.002 ± 0.021 | −0.003 ± 0.020 | −0.011 ± 0.025 | −0.007 ± 0.011 |
| Scaled 24 minus scaled 18 | −0.057 ± 0.166 | −0.033 ± 0.117 | −0.022 ± 0.080 | −0.033 ± 0.088 |
| Scaled 18 minus earlier eight-shell spin state | −2.785 ± 0.596 | −2.508 ± 0.354 | −2.736 ± 0.402 | −2.691 ± 0.376 |

The scaled 18-step absolute estimates across all runs were −0.01981161 ± 0.00000075 Ha/e for 310052 and −0.01980905 ± 0.00000104 for 685120. The paired changes versus 12 were −0.328 ± 0.070 and −0.158 ± 0.075 µHa/e, respectively. Per-seed changes ranged from −0.449 to −0.118. Every leave-one-chain estimate favored 18 steps. Two of sixteen half-run estimates favored 12. The incremental rule matched scaling within uncertainty. It offers a way to extend a learned amplitude using only the extra displacement. Reducing the full amplitude to the tied rule was less effective.

## Sampling and uncertainty

- Training seeds 642817–642820 were used for the earlier fits and for geometric scalar and amplitude controls only. The fit used the normalized finite-map energy for the scalars. The amplitude refits used a regularized Newton step at the learned coefficients. fit_geometry.py records the choices.
- Two fresh baseline seeds 643151 and 643152 supplied 19,200 observations. The companion archived pair 643021 and 643022 supplied another 19,200. Each seed has 24 independent chains of 400 retained points, with 1,000 discarded blocks and stride three. The archived pair was used in the preceding joint study. The geometric candidates were frozen before scoring the new samples. The depth test is a follow-up on the same samples. Eighteen steps was the primary depth comparison. Nine, fifteen and twenty-four were exploratory.
- Four earlier evaluation seeds 642831, 642832, 642891 and 642892 were added retrospectively for the depth check after seeing the first estimates. All eight runs together contain 76,800 observations with serial correlation. None of these seeds entered the fit. The minimum weight overlap at 18 steps was 0.948. Fresh rank-normalized split R-hat was below 1.010 for reference energy and the lowest spin and charge powers. This does not establish equilibration of every observable.
- The estimator and kinetic integration by parts follow the joint fit. For the exact volume term, trace_gradient.cpp evaluates the derivative of log det for each elementary step by contracting its Hessian derivative with the inverse Jacobian. geometry_fields.py transports these derivatives through the composition. JAX autodiff independently checked the result on 24 configurations, with maximum absolute gradient error below 3e−15. See [checks](geometry/jacobian_checks.json). Amplitude, symmetry and kinetic checks of exported adapters are in the two steps directories.
- Error estimates take the largest of the chain jackknife, chain influence and block estimates using lengths 20, 50, 100 and 200. Seeds combine within each starting checkpoint before equal averaging across checkpoints. Each combination uses the larger of propagated or empirical standard error. No multiplicity adjustment or correction for possible common sampling bias was made. The two fresh runs alone do not resolve the depth effect at two standard errors. The evidence is stronger when the earlier samples are included.

## Reproduction

From this directory, with NumPy and SciPy and the adjacent packages present, run the following to verify the saved series. [The eight-seed analysis](geometry/repeat.json) includes independent paired contrasts against the eight-shell reference, recomputed over the same points.

```sh
sha256sum -c SHA256SUMS
python replay_geometry.py
python replay_repeat.py
```

For regeneration, copy the contents of HEG2D-triads, HEG2D-wave-backflow, HEG2D-joint-wave and HEG2D-geometry in that order onto a disposable copy of their parent neural directory. Use the earlier pinned Python environment and a C++ compiler. The original and new measurement files are included across these folders. To replace only the new trajectories run sample_geometry.py before prep_geometry.py in a disposable copy. Remove old summaries in that copy before recording replacement results.

```sh
source ./env.sh
g++ -O3 -ffast-math -march=native -shared -fPIC orbit_hessian.cpp -o flow/orbit.so
g++ -O3 -ffast-math -march=native -shared -fPIC trace_gradient.cpp -o geometry/trace.so
python prepare_flow.py
python prepare_flow.py new
python prep_combined.py
python prep_geometry.py
python geometry_fields.py train
python fit_geometry.py
python geometry_fields.py archive
python geometry_fields.py fresh
python eval_geometry.py
python depth_geometry.py
python repeat_geometry.py
python bridge_geometry.py
python check_geometry.py
python export_geometry.py
python check_depth.py 18
python check_depth.py 24
python replay_geometry.py
python replay_repeat.py
```

New code is Apache-2.0 and builds on the existing HEG2D work.
