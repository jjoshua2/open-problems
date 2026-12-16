# Predicting the displacement in the 26-electron gas

**Research only.** Square HEG2D, Γ, 13 + 13 electrons, rₛ = 50, two frozen starting checkpoints. The reference is the [compact trial](../HEG2D-trail). The [previous experiments](../HEG2D-laws) introduced the Coulomb replacement. All differences below are first minus second, in µHa per electron, with one estimated standard error. Negative favors the first trial.

**Coulomb 8 is the leading candidate.** All six runs favored it over Coulomb 5 and compact. On the two new bridges its absolute energy was −19,824.95 ± 1.11 µHa/e. The gain over five steps was 1.20 and 1.01 on the two checkpoints. The gain over compact varied more across runs. The outer field estimated from samples came close once rescaled, but its exact strength remains an empirical choice. Next, test a direct Coulomb 8 ensemble with independent starts that cover the slow structural modes. Compare against the [frozen Coulomb 8 adapter](../HEG2D-laws/laws/coulomb4_8) before changing the parameters again.

![Paired energy differences and displacement scan](balance.png)

## Separate samples for checking the selected models

| Paired change | First four runs | Two new runs |
|---|---:|---:|
| Coulomb 5 − compact | −1.829 ± 0.598 | −3.334 ± 0.868 |
| Coulomb 8 − compact | −2.753 ± 0.818 | −4.437 ± 1.153 |
| Coulomb 8 − Coulomb 5 | −0.924 ± 0.293 | −1.103 ± 0.385 |
| Coulomb 8 − fitted pair at 8 | −1.023 ± 0.138 | −1.145 ± 0.139 |
| Projected 1.75 − compact | −2.746 ± 0.725 | −4.173 ± 1.045 |
| Projected 1.75 − projected 1.00 | −1.377 ± 0.329 | −1.683 ± 0.385 |
| Projected 1.75 − Coulomb 8 | +0.006 ± 0.438 | +0.263 ± 0.452 |

The first four runs sampled Coulomb 5 twice and a compact/Coulomb 5 mixture twice. The two new runs sampled a compact/Coulomb 8 mixture after the initial comparisons. Each pair uses checkpoints 310052 and 685120. These are separate random draws at one system size and density. The first four runs informed the 1.75 multiplier. Only the last pair tests that selection on fresh configurations. Both cohorts use the same underlying trained states. No official verifier or external leaderboard score is involved.

The five-step comparison to compact agreed between direct sampling (−1.826 ± 0.998) and the first mixture (−1.831 ± 0.657). Dropping any one of those four runs gave −2.04 to −1.62. Eight minus five was −0.929 in the first half and −0.884 in the second. Replacing the fitted pair amplitude alone at matched depth gave −0.232 ± 0.079 at five steps and −1.023 ± 0.138 at eight. Keep the [previous runs](../HEG2D-laws) in view. Their eight-minus-five estimate was +0.111 ± 0.901 with slower mixing.

## The equation behind the test

Let x be fractional coordinates, L = 50√(26π) bohr and f = log|Ψ| for the compact state. Work away from a node. For H = −Δₓ/(2L²) + V, differentiating exp(−tτH)Ψ at t = 0 gives the exact unnormalized equation

$$
\partial_t f = -\tau V + \frac{\tau}{2L^2}\big(\Delta f + |\nabla f|^2\big).
$$

The trial moves x to y = x + tD(x) + O(t²) and adds −t[τVℓ(x) + κ|D(x)|²] to f(x). Here κ = L²/(2τ) and τ = 18.9698943 in inverse Hartree, inherited from the previous fit. At **fixed output y**, the input moves backward. Completing the square gives

$$
-D\cdot\nabla f - \kappa |D|^2 =
\frac{\tau}{2L^2}|\nabla f|^2 - \kappa |D-D_*|^2,
\qquad D_*=-\frac{\tau}{L^2}\nabla f.
$$

The Laplacian term is exactly −½ div D*. This suggests two tests. First estimate D* from compact samples. Then add a divergence term to the trial amplitude. The identity is local in time. D* can be singular at fermion nodes and its smooth projection cannot generally reproduce it. Also a constant shift of log amplitude cancels upon normalization. Maximizing the right-hand side pointwise need not minimize variational energy.

For the six smooth periodic charge fields gᵢ, integration by parts with density proportional to |Ψ|² gives

$$
G_{ij}=\langle g_i\cdot g_j\rangle,\quad b_i=\tfrac12\langle\nabla\cdot g_i\rangle,\quad
q=\frac{\tau}{L^2}G^{-1} b,\qquad D_q=\sum_i q_i g_i.
$$

This is a linear projection using the [score-matching identity](https://www.jmlr.org/papers/v6/hyvarinen05a.html). The [archived coefficients](../HEG2D-laws/laws/projection.json) came from four compact runs. Dq has cosine 0.9773 with the fitted field in the G metric and 68.41% of its RMS size. Matching the total mean-square log gradient predicts c = 1.04687 from [these moments](balance/scale.json). That puts the RMS at 71.62% of the fitted field. This normalization is a hypothesis. It uses no new energy fit.

### How much of the prediction survives?

All strength tests hold total t = 1. They scale the velocity and its quadratic cost together. The potential remains at the input, softened only in the trial amplitude with ℓ = 4√τ as in [the preceding study](../HEG2D-laws). Physical energies always use the bare periodic interaction. The comparison at fixed time uses eight substeps of length 1/8. The named **Coulomb 8** model instead uses eight steps of length 0.2, giving t = 1.6. This distinction matters.

| Field at t = 1 | Difference from fitted field, same time and step count |
|---|---:|
| 0.70 × fitted | +0.658 ± 0.181 |
| 0.85 × fitted | +0.262 ± 0.100 |
| 1.15 × fitted | +0.047 ± 0.107 |
| Dq | +0.456 ± 0.231 |
| 1.04687 Dq, kinetic normalization | +0.367 ± 0.224 |
| 1.25 Dq | −0.061 ± 0.240 |
| 1.50 Dq | −0.598 ± 0.307 |

The extended scan uses 11 equal substeps, D = c Dq and an additional log amplitude −a div(Dq)/2 at the input. The trace uses the **unscaled** projection for all c. This separates the estimate of the missing Laplacian from the choice of velocity. At c = 1, the full term raised energy by 0.327 ± 0.058. At c = 1.75, adding half the term changed the point estimate by only −0.038. The derivation explains a missing first derivative, while the measured energy favors a stronger field and gives little reason to retain the trace term at c = 1.75.

| c | a = 0 | a = 0.5 | a = 1 |
|---:|---:|---:|---:|
| 0.5 | +1.530 ± 0.328 | +1.430 ± 0.341 | +1.489 ± 0.356 |
| 1.0 | +0.459 ± 0.229 | +0.550 ± 0.234 | +0.787 ± 0.240 |
| 1.5 | −0.595 ± 0.305 | −0.555 ± 0.303 | −0.386 ± 0.301 |
| 1.75 | −0.918 ± 0.412 | −0.956 ± 0.409 | −0.874 ± 0.407 |
| 2.0 | −0.693 ± 0.545 | −0.828 ± 0.543 | −0.849 ± 0.542 |

The table uses Coulomb 5 as the common reference. All values come from the initial four runs. The [projected adapter](balance/projected175) fixes c = 1.75, a = 0 and 11 steps. Its estimated per-step contraction bound is 0.647. The smaller step size and the change in field both matter for cost. The compact layers still contain learned parameters, so this only replaces the outer velocity. [Taddei et al.](https://arxiv.org/abs/1501.02199) provide prior work on iterated backflow. We make no priority claim for that approach or for score matching.

## Sampling and independent checks

The proposal follows the cumulative-update idea in [Liu et al.](https://arxiv.org/abs/1611.09364). A frozen 39-feature regression approximates the log-density correction in the original sampling coordinates. Its four training sets were 646311, 646312, 647011 and 647012. On the unused archive 647114, the standard deviation of that correction fell from 2.57 to 0.359 for Coulomb 5, and from 2.12 to 0.338 for the five-step bridge. The eight-step bridge reuses the latter guide without retraining.

Two repetitions of a palindrome of five Gaussian moves, eight opposite-spin swaps and five Gaussian moves give a reversible proposal for the guided density. Each block is accepted with probability min(1, exp[R(new) − R(old)]), where R is the exact log target minus the log guide. The common reference density cancels. The acceptance correction includes every flow determinant. Each bridge sums unnormalized densities in the same preimage coordinates, with log offsets 10.295 for Coulomb 5 and 16.26 for Coulomb 8. Different offsets change the allocation of samples. The estimator uses each actual target.

Each run uses 24 independently initialized chains, 500 preliminary reference moves, 1,000 guided warmup blocks, then 400 saved states per chain at two blocks per state. There are 57,600 retained configurations across six runs. Final block acceptance was 84.9–85.5% in the initial set and 81.1–81.6% on the new bridges. The preceding sampler had 14–21% on different targets. These rates do not measure wall-clock efficiency.

Reconstructed log densities matched the actual direct and mixture targets within 4 × 10⁻¹³. On the new bridges, overlap fractions were 77–79% for Coulomb 8 and 85–87% for Projected 1.75. Rank-normalized folded split R-hat stayed below 1.005 for the weighted energy influences of each sampling study’s main Coulomb trial. A slower diagnostic tracks the four individual charge powers from (5, ±2) and (2, ±5) and their mean in the **original sampling coordinates**. The maximum over these diagnostics and runs fell from 1.209 in the previous four runs to 1.038 here. This is a warning about incomplete structural mixing. It does not measure long-range order in the final physical coordinates.

The reported errors use paired self-normalized importance weights. For each run we take the maximum of the chain, delete-one-chain jackknife, and batch estimates at lengths 20, 50, 100 and 200. At each pooling stage we take the larger of propagated uncertainty and scatter of the estimates. The initial four runs are grouped by checkpoint first. The two new runs use one seed per checkpoint. The overlap fractions in the JSON measure weight concentration only. Dependence, residual structural trapping, ratio bias, and choices after multiple comparisons remain limitations. Differences near zero do not establish equivalence.

**Pointwise energy check.** For y = x + d(x), log amplitude f(x) + A(x), B = (I + d′)⁻¹ and output gradient r = Bᵀ∇(f + A), the log Hessian transforms as

$$
H_y=B^T\left[H_x+H_A-\sum_i r_i\nabla^2 d_i\right]B.
$$

[The implementation](point_balance.py) uses JAX for the starting Hessian and propagates this formula through the remaining maps. The softened interaction Hessian uses centered differences of the analytic gradient at 10⁻⁶ in fractional coordinates. On 48 archived original five-step points, the maximum energy difference against signed-wavefunction finite differences was 0.001013 µHa/e. On 768 systematically subsampled **direct Coulomb 5** draws the pointwise minus integrated energy was −1.83 ± 4.04 µHa/e. This larger check finds no resolved discrepancy, and is too coarse to verify a one-unit gain. The two estimates share samples and some kernels.

[Adapter checks](balance/projected175/checks.json) cover same-spin exchange, translation, periodic wrap, axis reflection, log magnitude, a gradient and an outer-map test kinetic energy on both checkpoints. Maximum log and gradient errors were below 9 × 10⁻¹³ and 5 × 10⁻¹². This is internal validation.

## Replay

Keep the sibling HEG2D-laws and HEG2D-trail directories in place. NumPy and SciPy suffice to recompute every paired comparison from the deposited series and compare with [the initial analysis](balance/summary.json) and [the confirmation](balance/confirmation.json). The plot also needs Matplotlib.

```bash
sha256sum -c --quiet SHA256SUMS
python replay_balance.py
python replay_hold.py
python plot_balance.py
```

For full recomputation, use the disposable working overlay described in [HEG2D-laws](../HEG2D-laws), including its compiled dependencies and compact physical caches. Copy this directory into it last. Commands below use that working directory. Optional sampling can differ across builds and replaces draws, so retain a clean archive. The prior projection coefficients are fixed. If generating new results, use a fresh output copy without the two summary JSON files and use the replay scripts with --write. The sampling and cache scripts use the deposited seeds.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=7
export JAX_ENABLE_X64=1 JAX_PLATFORMS=cpu
g++ -O3 -march=native -ffast-math -shared -fPIC balance_density.cpp scaled.cpp -o balance/target.so
python surrogate.py
# python sample_balance.py
# python sample_balance.py --eight
python prep_balance.py 648011 648012 648113 648114 648221 648222
python eval_balance.py
python eval_balance.py --eight
python scale_balance.py
python trace_balance.py
python hold_balance.py
python point_balance.py
python verify_balance.py 11
python replay_balance.py
python replay_hold.py
```
