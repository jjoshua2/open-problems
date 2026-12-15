# A single squared field for three-electron correlations

**The compact model lowered the energy estimate by 4.79 ± 1.04 µHa per electron on two new confirmation runs.** It uses the same field to move electrons and adjust the wavefunction amplitude. Replacing 21 angular coefficients with one fitted multiplier gave essentially the same energy as the lightly regularized full model. Both models build on the [previous two-scale state](../HEG2D-path) without changing its neural weights.

The test is limited to the square 26-electron HEG2D cell with 13 electrons per spin at Γ and rₛ = 50. These are research estimates from paired sampling. The states have no independent leaderboard score.

![Radial displacement and paired comparison of angular amplitude models](comparison.png)

## Candidate for independent scoring

Use the [compact state.py](coupled/motion/state.py) with [scaled_310052.npz](coupled/motion/scaled_310052.npz) and [scaled_685120.npz](coupled/motion/scaled_685120.npz) separately. The checkpoints are copies of the underlying neural arrays. The state adapter contains the additional physics. [Full, lighter penalty](coupled/weak) and [full, original penalty](coupled/moderate) are controls.

| Confirmation | Two-scale energy, Ha/e | Compact energy, Ha/e | Paired change, µHa/e |
|---|---:|---:|---:|
| 310052 | −0.01982072 ± 0.00000205 | −0.01982533 ± 0.00000213 | −4.61 ± 1.60 |
| 685120 | −0.01981999 ± 0.00000224 | −0.01982495 ± 0.00000241 | −4.96 ± 1.33 |
| Equal-weight mean | −0.01982035 ± 0.00000152 | −0.01982514 ± 0.00000161 | −4.79 ± 1.04 |

Both halves of both runs favored the compact state. The changes were −4.09 and −5.10 for 310052, and −3.36 and −6.51 for 685120. Deleting any one chain left the sign unchanged. Importance weight fractions exceeded 88% for both states, before adjusting for time correlation. The maximum pointwise log normalization residual was below 3.0e−13.

Only one new confirmation run per checkpoint is available. Rank-normalized split R-hat reached 1.015 for the compact energy, 1.011 for the paired influence and 1.035 for the density correction. The latter suggests slow mixing. Longer independent sampling directly from the compact model is the priority before treating the absolute energy as precise. The earlier state has a different absolute estimate on these draws than in its original report. Use the paired differences on the same samples.

## What the comparisons say

All rows below use the same new displacement. Only the amplitude changes. Negative numbers favor the variant over the prior two-scale state. Values are µHa per electron with one estimated standard error.

| Amplitude | Four development runs | Two confirmation runs |
|---|---:|---:|
| Six pair coefficients | −1.34 ± 0.85 | −1.33 ± 1.08 |
| Pair terms and separate squares at six scales | −3.06 ± 0.91 | −3.00 ± 1.06 |
| Pair terms and full angular matrix | −3.89 ± 0.97 | −3.78 ± 1.05 |
| Pair terms and one square of the displacement | −5.05 ± 1.15 | −4.79 ± 1.04 |
| Pair terms and full matrix with lighter penalty | −5.13 ± 1.13 | −4.78 ± 1.04 |

On the confirmation draws the compact state beat the pair-only fit by 3.45 ± 0.36 and the separate squares by 1.79 ± 0.26. The lighter full fit minus the compact fit gave +0.005 ± 0.102. The full fit had led by 0.079 ± 0.026 during development. Its apparent advantage did not replicate. The close comparison suggests that much of the useful angular structure is encoded by the motion itself. It does not uniquely identify a physical law.

We also tested a spin-dependent displacement separately. The smaller spin models gained only 0.22 ± 0.21 and 0.27 ± 0.22 on the development draws. The stronger charge displacement gained 3.03 ± 1.36 with lower overlap, and a single-width variant gained 1.36 ± 1.20. The confirmation focused on the moderate charge displacement and its amplitude choices.

## Physics of the added layer

Let x be the fractional coordinates of the previous [two-scale path state](../HEG2D-path). The six widths are b = 0.65, 1, 1.6, 2.5, 4 and 6.5. Define the scalar field U and its associated displacement g for each width,

    U_b(x) = (2π/N) Σ_ij Σ_m exp(−4π² b |x_i − x_j + m|²) + constant
    g_b(x) = ∇U_b(x) / (192π² b)
    D(x) = Σ_b p_b g_b(x)
    x_{j+1} = x_j + D(x_j)/3,     j = 0, 1, 2.

Here N = 26 and m runs over periodic images. We use the nearest image and offsets −1, 0 and 1 in each axis. The C++ code drops terms with exponent below −45 and nonzero self images. The latter change only an additive constant. The coordinate rule is shared across the compact and full amplitude fits. With p rounded for display it is

    p = [0.557584, 1.181185, 1.668466, 1.574718, 0.152451, −2.512054].

The narrowest component offsets some of the inward displacement at short distances. For a single pair in the nearest image, the combined inward displacement peaks around 0.943 rₛ, at 0.01545 rₛ per electron per step. D is a fitted displacement, not the Coulomb force. The negative component does not by itself imply a net repulsion.

In the compact model the log amplitude at x₃ is

    log |ψ_new(x₃)| = log |ψ_split(x₀)| + Σ_b a_b U_b(x₀) + 4096 c ‖D(x₀)‖²,

with c = −1.314039 and six fitted pair coefficients. The 4096 is a choice of basis normalization. The sign comes from the inverse point x₀. The squared field is evaluated once before motion. In the full model the last term is 4096 Σ_{b≤d} A_bd g_b·g_d. A single square therefore ties 21 angular coefficients to the six displacement coefficients and one scalar. The new layer has 13 fitted numbers in the compact version and 33 in the full version, excluding discrete design choices. All underlying neural arrays are frozen.

The squared norm includes both individual pair terms and cross terms between neighbors of the same electron. Those cross terms depend on the angles between the neighbors. Changing the relative weights of the radial components changes which triangles contribute. The comparison with separately squared fields probes coupling between length scales. The comparison with a pair-only amplitude probes the entire angular basis, including its pair contributions. Neither comparison isolates a pure nodal energy.

## What was fitted, and what was held out

1. The four mixture runs 644131, 644132, 644251 and 644252 from the prior study became training data for this layer. We computed the energy gradient and curvature for 12 radial fields, six charge and six signed by the product of the two spins. Their upper-triangular inner products add 78 possible amplitude features. [solve_coupled.py](solve_coupled.py) compares subspaces by leaving out one run at a time. Some weakly regularized quadratic fits were unstable. [search.log](coupled/search.log) records those failures too.
2. [finite_coupled.py](finite_coupled.py) screens finite steps on every 24th observation of each 1,200-point block. [train_coupled.py](train_coupled.py) refits on every second training observation. The main charge direction uses 0.1 relative diagonal damping of the response Hessian. The stronger direction uses 0.05. A single-width control uses b = 1.6 and total coefficient 8. A longer coefficient-12 trial had only about 5% training weight fraction and was excluded from the fresh comparisons. The spin-only trial keeps the smaller pair and separately squared bases.
3. Four new independent runs, 644371, 644372, 644491 and 644492, sampled the **previous** two-scale state directly. We used them to evaluate the initial models and guide follow-up comparisons. These are development data for the compact rule. [compress_coupled.py](compress_coupled.py) still fits the numerical coefficients only on the training draws. It tests a prescribed field, the displacement itself, the leading eigenvector and a reoptimized rank-one matrix. The original full fit uses a 0.04 squared-coefficient penalty, and the lighter full fit uses 0.001. The projected fit uses 0.04 on its reduced coefficients. These penalties act in different bases. The lightly penalized full model is important for distinguishing simplification from a change in effective regularization.
4. Two more runs, 644611 and 644612, were generated after freezing the compact and flexible candidates. They sample a mixture of the previous and compact densities in common reference coordinates. The shift between unnormalized log densities was estimated from the four training ensembles. Replay checks the sum of the two adjusted density ratios pointwise. Other states, including the flexible one, use the same mixture with importance weights. All comparisons are self-normalized within each run.

Each new run starts 24 chains independently, burns in 800 composite proposals and keeps 400 observations per chain spaced by two proposals. Reversible position and spin proposals and two successive Metropolis corrections follow the [previous sampler](../HEG2D-path). Rejected proposals remain represented. We retained 57,600 samples across 144 chains. Each reported uncertainty uses the largest of paired chain-mean, delete-chain jackknife and 20, 50, 100 and 200 observation block errors. Equal-weight pooling takes the larger of propagated error and empirical scatter, first within checkpoint when replicated, then between checkpoints. These are estimated standard errors. They do not cover shared bias, imperfect mixing or selection among architectures.

## Numerical checks

For fixed coordinates, the log weight is linear and the integrated energy is quadratic in the amplitude coefficients. The change of variables includes the Jacobian determinant in the sampling density. Each step updates the kinetic covector with the inverse transpose and the integration-by-parts vector with the forward Jacobian. [test_coupled.py](test_coupled.py) checks spin relabeling, the angular gradients, periodic divergence controls and the first two directional energy derivatives. The largest energy derivative discrepancies in three random directions on eight points were below 1.2e−9 and 4.6e−7 µHa/e for the first and second derivatives.

For the exported maps the nearest-image pair displacement Hessian has radial and tangential eigenvalues proportional to (1−2z) exp(−z) and exp(−z), with z = 4π² b r². [bound](finite_coupled.py) bounds the signed sum over scales before taking absolute values, adding a derivative margin for the distance-squared grid and the tails of neighboring images. The complete-graph Laplacian bound gives a per-step factor below 0.621 for the smooth map up to negligible image truncation. The inverse uses fixed-point iteration and implicit differentiation.

[check_coupled.py](check_coupled.py) checks exchange sign, periodicity, translation, axis interchange and full log gradients against the forward calculation on both checkpoints. Its second derivative test uses a smooth input on the added layer to isolate its inverse. The comparison of log amplitudes allows a tiny constant from self images. Full local kinetic checks are separate.

The main estimates use the integrated kinetic estimator. For an independent pointwise calculation we used the forward identity for the entire transformation T from the reference coordinates, with J = ∂T and r the final log gradient,

    H_final = J⁻ᵀ [H_log(initial amplitude including corrections) − H_(r · T)] J⁻¹.

Here r is held fixed inside the Hessian. The trace and squared gradient give the local kinetic energy. We evaluated 384 baseline points and 192 candidate points, with 192 matched observations across the four development runs. The paired local difference was −4.90 ± 4.24 µHa/e. That is a low-precision consistency check on shared samples. On one baseline point the direct inverse and forward local energies agreed to within 1e−10 µHa/e. Neither test is an external verifier score.

A separate variance experiment uses periodic identities ⟨div g + 2g·∇ log |ψ|⟩ = 0. Coefficients learned on the four training runs changed the moderate model's development comparison from −3.89 ± 0.97 to −3.72 ± 0.61 µHa/e. All headline results use the original estimator.

## Replay from a checkout

Keep the neighboring research packages in place. Run from this directory with NumPy and SciPy, plus Matplotlib for the plot. The paired comparisons, normalization checks and local-energy summaries use deposited series.

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
sha256sum -c --quiet SHA256SUMS
python diagnostic_coupled.py
python replay_coupled.py
python inspect_coupled.py
python plot_coupled.py
```

For regeneration, use a disposable copy of the neural directory and the x64 environment with fork-based process pools from [HEG2D-path](../HEG2D-path). Overlay the prior studies in the order documented there, build their C++ kernels and regenerate the six prior base caches under evolve. Overlay this package last. The commands below use the deposited raw samples. To generate new draws uncomment the two sampler commands. Keep the frozen parameters and shift paired with their original draws. If changing them, regenerate the corresponding samples and remove old report and final JSON in the disposable copy.

```sh
source ./env.sh
g++ -O3 -march=native -ffast-math -shared -fPIC radial.cpp -o coupled/radial.so
g++ -O3 -march=native -ffast-math -shared -fPIC control.cpp -o coupled/control.so
g++ -O3 -march=native -ffast-math -shared -fPIC density.cpp scaled.cpp -o coupled/density.so
g++ -O3 -march=native -ffast-math -shared -fPIC confirm_density.cpp scaled.cpp -o coupled/confirm.so
python push_coupled.py
python test_coupled.py
python radial_coupled.py
python solve_coupled.py
python finite_coupled.py
python train_coupled.py
# python draw_coupled.py 644371 644372 644491 644492
bash prepare_coupled.sh
python eval_coupled.py train moderate strong pure
bash fresh_coupled.sh
python compress_coupled.py
python eval_coupled.py fresh compressed
python export_coupled.py motion moderate weak
python check_coupled.py motion moderate weak
python shift_coupled.py
# python confirm_coupled.py 644611 644612
bash holdout_coupled.sh
python local_coupled.py 0 644371 > coupled/local.log
python forward_coupled.py 100 644371 644372 644491 644492
python verify_local_coupled.py
python diagnostic_coupled.py
python replay_coupled.py
python inspect_coupled.py
```

The compressed model stores the square directly in the adapter. The local series were evaluated with its algebraically expanded upper-triangular form. The exporter verifies that the two sets of coefficients agree. All new code is Apache-2.0. This package is separate from the submitted PR.
