# Joint fitting on pinned Gamma chains

[opt91.py](opt91.py) takes a single independent [sample91](sample91.py) bank of the all-up triangular 91-electron crystal at $r_s=40$. Use the HEG research root after building [the Gamma kernel](build91.py). This example uses placeholder bank and model stems.

~~~bash
source gamma91/env.sh
nice -n 18 python3 gamma91/opt91.py KEY TAG --half TAGhalf --amp TAGamp
nice -n 18 python3 gamma91/opt91.py KEY TAGdensity --fourier
~~~

The first command keeps the parent Fourier field fixed. The second fits all of its quadratic and cubic density coefficients jointly in the existing mesh order. Both use `day/data/KEY.json` and `work/day/KEY.npz` and save fresh `day/data/TAG.json` models for [Crystal91](crystal91.py). The CLI refuses to overwrite models. `--half` saves exactly half the accepted displacement and `--amp` saves an independently limited amplitude-only step. Model parameters include all unchanged slots and the complete Fourier coefficients.

## Which coordinates change

The native amplitudes use the [day scalar columns](../day/joint2.py) plus the continuous scale `p[40]` of the first dipole block. At full polarization only the sum of `p[1:10]` and `p[10:19]` enters. The first nine vary and the second nine stay fixed. Redundant spin-dependent dipole and quadrupole coefficients remain zero. Gate offsets 39, 72 and 98 absorb the mean linear response of their respective latent features. The discrete gate order, radial cutoffs and boundary flags remain unchanged.

The spatial parameters are the Gaussian precision `p[0]`, three flow strengths `p[95:98]` and seven combinations of the eight radial coefficients. The [Bernstein basis](../motion/flex.py) makes the derivative of the *increment* of the radial multiplier vanish at zero. The existing slope survives. Both slots for the radial polynomial remain identical. All moves keep the Gamma wraps, particle count and pinned lattice fixed.

## Fit and safeguards

For parameter direction $i$, let $O_i$ be the derivative of the signed amplitude ratio to the parent at zero step. Its spatial gradient follows by differentiating the ratio times the difference of the two log gradients. A perturbed determinant can change sign. At regular samples the derivative agrees with the logarithmic derivative. The implementation checks mixed directions against the full evaluator, both below the 20th score percentile and near the 90th to 98th percentiles. A scalar-only native library skips determinants for the smooth derivatives. If absent, the full native kernel is used.

The smooth amplitude force is $b_i=\mathrm{Cov}(O_i,E_L)$, and the gradient metric is $G_{ij}=K\langle\nabla O_i\cdot\nabla O_j\rangle$, $K=5\times10^5/(91\cdot40^2)$ in µHa/e. The diagnostic gain is $-2b^T\delta-\delta^TG\delta$. This quadratic proxy omits local-energy curvature and finite displacements of nodes. For a spatial column, multiply its gradient by $y=\min(1,8N/|\nabla\log|\psi||^2)$ before computing the metric. Multiply the centered force product by $y(9-15y+7y^2)$, which reaches $81/49$ at $3/7$. This regularizes the strongest poles and amplifies intermediate scores. The resulting force can be biased. `gainRawForce` reports the same displacement and metric with the unmodified force. `--cutoff` replaces 8.

A weak penalty in native units stabilizes saturated gates. Normalize by kinetic length, add diagonal damping `--ridge` (default .085, doubled on density and spatial coordinates) and whiten by a triangular Cholesky solve. With amplitudes first, the last columns of the inverse transpose factor automatically include the compensating amplitude changes from the Schur complement. Within each of the three groups, compare squared whitened force with its estimated noise trace from recentered chain deletions. The retained fraction is $1-\mathrm{noise}/\mathrm{power}$ floored at .15 for native amplitudes, .05 for Fourier and .10 for spatial changes. `--plain` sets these factors to one. This shrinkage is a training heuristic.

The default `--rate .72` is limited by log-amplitude SD .24 (`--limit`), the change in the radial multiplier and its radial Jacobian, the gate offsets, Gaussian precision and gate scale. On up to 768 training positions the actual full log-amplitude change must have nonlinear SD at most .12, relative weight peak below 16 and weight ESS fraction at least .65. Halve an unstable proposal up to five times. The saved half step is measured without further rescaling. Every attempt records sign flips. No sign flips in these frames would still permit node motion elsewhere.

Use `--stride` for a fixed subsample interval. By default the program targets at most 8192 frames with staggered offsets and equal samples from each chain. Allow about two native evaluations per varied non-Fourier column per sampled configuration, most with the cheaper scalar library. The first timed chunk gives a local cost estimate. Optional Fourier cost grows quadratically with the number of columns in the gradient product. The faster OpenMP reduction uses `work/day/gram.so` if present, otherwise the code uses a single-threaded BLAS product under the supplied environment. The full input bank is loaded once.

**The training gain and linear SE cannot certify a lower energy.** The parameter direction and the sampled metric were learned from those same chains. Inspect a disjoint directly sampled bank per candidate, including chain and blocked energy errors, kinetic balance, motion and sign sensitivity. For changed nodes a paired gain needs a two-sided test. Pinned and translated trials need separate validation.
