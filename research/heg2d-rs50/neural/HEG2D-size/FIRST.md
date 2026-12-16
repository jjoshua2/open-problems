# Physics-first training in the balanced 26-electron square

[Standard experiment](EQUATION_TESTS.md) · [Previous retraining](ADJUST.md) · [Decisions](first/decisions.json) · [Direct model](first_state.py) · [Replay](replay_first.sh)

**A useful charge initializer came out of the double-counting problem.** Start from the finite-cell collective prediction, subtract the charge already supplied by the real-space pair and displacement terms, and restore a small constant across the retained shells. This recovered almost all the value of the fitted Fourier initialization on two fresh evaluation sets. It did not establish a better final energy than the fitted model. Keep the previous ten-term refit as the conservative candidate for the 16-step square.

All numbers are µHa per electron, with one estimated sampling SE. Positive savings mean the second state has lower energy. Native states here have capped displacement, orbital backflow and the neural Jastrow but no outer coordinate map. The [16-step family](ARC.md) is scored separately. The system has 13 electrons of each spin at Γ. The findings concern finite variational states at this size. No leaderboard change.

## 1. The equation

The zero-shell and Gaussian-only resets failed [compression](first/starts.json) before optimization. Their largest volume-adjusted log ratios were +106 and +76 on the same backgrounds where the fitted-shell reset gave −56. The polynomial and displacement layers of this checkpoint were designed alongside large charge weights. A Gaussian alone cannot safely replace them in this construction. We kept the compact cusp carrier, the underlying real-space pair, spin and backflow polynomials, and the displacement cap. The same-spin and opposite-spin pair slopes are 1/3 and 1. They are properties of the pair component. No claim of an exact many-body cusp through arbitrary coordinate transforms is made.

Use one representative per ±K pair and write the shell log amplitude as $p_K(|\rho_K|^2-N)$, with positions in units of the box side. Put $K=2\pi |m|$ and $q=r_s|k_{\rm physical}|=K/\sqrt{N\pi}$. The interaction in two dimensions gives $4n v(k)/k^2=8r_s/q^3$ in atomic units for $v(k)=2\pi/k$ and $n=1/(\pi r_s^2)$. Using the exact finite occupation overlap for $S_0$, the [collective approximation](SHELL.md) gives

$$
T_K=\frac{S_0^{-1}-\sqrt{S_0^{-2}+8r_s/q^3}}{2N}.
$$

This adapts the Gaskell RPA form, see [QMCPACK §8, Eq. 8.19](https://docs.qmcpack.org/qmcpack_manual_v3.5.0.pdf#page=80). The 3D specialization in that manual has a different kernel. The tapered or plain Gaussian tested in this project is an empirical finite-band correction, with no claim that it supplies the long-wavelength singularity.

Take the charge averages $u=(u_{\parallel}+u_{\rm anti})/2$ and $\eta=(\eta_{\parallel}+\eta_{\rm anti})/2$ in the balanced cell. The compact real-space pair has a charge coefficient U, and the odd vector kernel $\eta(x)\mathbf x$ has Fourier transform $-i\hat K D$ where

$$
U_K=2\pi\int_0^{1/2} x u(x)J_0(Kx)\,dx,\qquad
D_K=2\pi\int_0^{1/2} x^2\eta(x)J_1(Kx)\,dx.
$$

The original amplitude includes a capped version of $c\sum_i|F_i|^2/2$ with $F_i=\sum_j\eta_{ij}\mathbf x_{ij}$. Before capping, replace the density of **centers** in this sum by N in the unit box, retaining density fluctuations in F. Parseval applied to the convolution gives $Nc\,D_K^2$ per half-shell mode. This is the quadratic uniform-density part. It leaves spin coupling, the fluctuating center density, the cap, and determinant response untreated. The resulting initializer is

$$
B_K=T_K-U_K-NcD_K^2,\qquad p_K=B_K+\delta.
$$

[Quadrature and code](first_balance.py) · [General square-shell calculation](first_edge.py)

The subtraction has a large effect. The first two $NcD_K^2$ are .15018 and .14496. The fitted shell coefficients are −.60460 and −.37046. The RMS shell mismatch at 50 fell from .06876 for T−U to .02065 for B. Six outer shells had nearly the same remaining mismatch. We chose $\delta=1/(2N)$ after seeing those residuals. That reduced RMS to .00521. This constant is a retrospective hypothesis. The new tests predicted how well this initializer would **train**, not previously unknown coefficients of the same source.

## 2. End-to-end neural experiment

[First registration](https://github.com/jjoshua2/open-problems/commit/908718e9c55b0453ced4998d08a2a0ea763f4acc) · [Second registration](https://github.com/jjoshua2/open-problems/commit/8ced229aee49c274a40bedea9a67c8e0574769da) · [Optimizer](first_train.py) · [Analytic energy and derivatives](first_obs.py)

All 896 trainable neural amplitude weights, 54 neural backflow readouts and eight charge coefficients are optimized jointly. The architecture fixes 104 random constants in the backflow feature map. Cold arms share random hidden features, zero output and nodal readouts. Warm starts from the trained network. The original fitted shells are prior, plasma is T−U, pure is B, and shift is B plus $1/(2N)$. Add and plus apply $-.3195446656(50/30)^{3/2}\exp(-q^2/4)/26$ to prior and plasma respectively at initialization only. All starts inherit other fitted physics.

Each arm uses 24 on-policy stochastic reconfiguration updates, 24 chains × 32 positions per step, 16 proposals between observations and 64 equilibration proposals per update. Initialization uses 4800 adaptive warmup proposals and the first retained position after 64 more. All starts use spin swaps. The normalized covariance solve includes cross-block terms, a .08 ridge and trust limits copied from the earlier joint trainer. Average post-update states 17–24. This matches the earlier 24-step count with one fifth of its per-step sample budget. It tests matched starts under a small budget, without matching the historical checkpoint's cumulative cost. All five parameter blocks moved. First and second seeds use common streams across their respective arms. One training realization per comparison limits generalization over optimization randomness.

### First training seed, Gaussian ablation

| Saving | [50 early](first/early_native.json) | [50 late](first/late_native.json) | [46](first/transfer_native.json) |
|---|---:|---:|---:|
| Fitted shells → also Gaussian | −2.584 ± .810 | −1.493 ± .981 | −1.632 ± .998 |
| Plasma → also Gaussian | 6.112 ± 1.616 | 6.456 ± 1.661 | 7.553 ± 1.725 |
| Fitted shells → plasma | −14.709 ± 2.514 | −17.189 ± 2.455 | −18.600 ± 2.835 |
| Fitted reset → warm | 1.243 ± .563 | 1.186 ± .558 | 1.475 ± .632 |
| Untouched → warm | .808 ± .279 | .456 ± .282 | .769 ± .331 |

The two windows are from the same chains. The Gaussian improved the incomplete starting point in all three comparisons. Its negative effect on the fitted start failed the two-SE replication rule. Both signs are plausible because the same Gaussian can move different starting points toward or away from an optimum.

### Second training seed, displaced charge prediction

| Saving with shift | [50](first/repeat_native.json) | [42, no target fitting](first/out_native.json) |
|---|---:|---:|
| Over plasma at initialization | 73.156 ± 9.641 | 128.226 ± 20.705 |
| Over plasma at step 8 | 37.383 ± 5.822 | 65.779 ± 9.389 |
| Over plasma at final average | 10.394 ± 2.703 | 19.336 ± 3.351 |
| Over B without constant at final average | 16.520 ± 2.360 | 25.466 ± 3.423 |
| Over plasma plus Gaussian at final average | 8.224 ± 1.788 | 14.890 ± 2.210 |
| Over fitted-shell reset at final average | −.292 ± .342 | .164 ± .572 |

Both prespecified point tests passed at both densities, above 5 versus plasma and pure, within 3 of prior. This is evidence for a useful initializer. No equivalence margin was tested statistically. The 42 test transports the trained 50 state with the [existing density prescription](arc_density.py), including the explicit cusp correction and square-root amplitude scaling. It does not fit or re-evaluate the plasma formula on the target. In this second training seed the Gaussian alone improved plasma by 2.170 ± 1.307 and 4.446 ± 1.903. Its benefit varied with the optimization run.

## 3. Can the empirical constant be removed?

A Fourier expansion truncated after M shells can be matched to its zero continuation by requiring the omitted coefficient to vanish. Set $\delta=-B_{M+1}$. This gives .02018 at 50 versus .01923 for the constant. The edge rule uses the pair polynomial and displacement kernel at the **first omitted shell**. This is a boundary condition, not an exact sum rule.

[Retrospective audit](first/edge.json) over the eight older four-shell checkpoints in HEG2D-hierarchy. These plain states have no displacement amplitude. Their real-space terms were optimized with the Fourier coefficients. RMS errors therefore measure reconstruction conditional on fitted inputs.

| N and spin | Radius | Unshifted B | Constant | Edge |
|---|---:|---:|---:|---:|
| 21 polarized | 10 | .00626 | .01821 | .00476 |
| 21 polarized | 20 | .01877 | .00596 | .00287 |
| 21 polarized | 30 | .04031 | .01948 | .01866 |
| 26 balanced | 10 | .00792 | .01361 | .00615 |
| 26 balanced | 20 | .01600 | .00680 | .00545 |
| 26 balanced | 30 | .03567 | .01975 | .01819 |
| 37 polarized | 30 | .05618 | .04595 | .04557 |
| 42 balanced | 30 | .03391 | .02393 | .02013 |

The boundary rule reduced error in all eight rows versus both alternatives. The 37-electron error is still large. This is a promising way to predict missing density dependence. There are no fresh energy tests across sizes here.

[50 follow-up](first/repeat_extra.json) · [42 follow-up](first/out_extra.json). Replacing the source constant by the edge rule while freezing all learned increments saved .045 ± .257 and .163 ± .351. Recomputing the boundary directly at 42 saved .101 ± .419. These small differences do not resolve an energy advantage. Applying the [triangular fourfold direction](cell_center.py) as an amplitude to the reset-and-trained shift state cost 10.00 ± .92 and 9.74 ± 1.75. Subtracting its uniform angular background reduced the cost to 1.96 ± .39 and 1.85 ± .51. These are diagnostic additions, with no angular retraining. Keep this specific angular term off.

## 4. Does neural training improve the best mapped state?

[Combined test registration](https://github.com/jjoshua2/open-problems/commit/0568ed179921b43c724e687ec3a4e3253c908d5f) · [New mixture](first_combo.py)

Use the same old 16-step map for all determinants. Native training can move nodes. The frozen physical correction changes ten old spectral and radial coefficients, bounded as in [ADJUST](ADJUST.md). On the initial bridge a late comparison of the physical update failed the .15 ESS threshold (.142). Preserve [early](first/early_map.json), [late](first/late_map.json) and [46](first/transfer_map.json) with all flags. Two new samples use the prior charge proposal on every mixture component to improve overlap after the map. Native-only contrasts on this shifted proposal failed diagnostics and are excluded.

| Saving, second neural training seed | [50](first/combo50.json) | [42](first/combo42.json) |
|---|---:|---:|
| Physical refit alone | .824 ± .329 | .617 ± .487 |
| Neural continuation alone | −.035 ± .363 | −.248 ± .389 |
| Both over original | .758 ± .474 | .347 ± .603 |
| Physical refit over neural continuation | .792 ± .313 | .595 ± .482 |
| Neural continuation over physical refit | −.067 ± .358 | −.270 ± .391 |

The combined prediction failed. The network was optimized on the native state, then composed with the map. End-to-end training through that outer map is a distinct open experiment. None of these comparisons implies the new initializer beats an already learned physical baseline.

## 5. What changed with warmup?

[Same-seed registration](https://github.com/jjoshua2/open-problems/commit/445a007be46e9cd6de082189d7b18a027d4ee487) · [Seed A](first/longa.json) · [Seed B](first/longb.json)

The old short versus long comparison changed seed. Repeat the original two seeds at 14400 warmup, retaining adaptation through the entire warmup as in the previous long run. The two-term increment over physical refitting was .035 ± .096 and −.062 ± .124. The equal average was **−.014 ± .078**, while the ten-term refit alone saved **1.512 ± .285**. Pairing by seed and chain index, longer minus shorter changes the increment by −.237 ± .120. The change in the full saving is −.124 ± .515. This suggests sensitivity to the adaptive protocol. It does not separate more mixing from longer proposal adaptation, nor establish a vanishing physical correlation. The separate fixed-width late mixture contrast failed overlap. Keep the two residual terms experimental.

## Methods and reproduction

- [Sampling](first_bridge.py) uses a log-sum-exp mixture of squared states with per-component constant log centers from old configurations. Every tested final determinant is represented. Charge-only proposal shifts in the combined test are removed from the weights. Proposal energy for the square root of the mixture equals posterior-weighted local energies minus the posterior variance of log gradients divided by twice the particle count and squared box length. [Native scores](first_score.py) and [mapped energies](first_map.py) use the same coordinates for paired comparisons. During development a missing linear cross term in the mapped estimator failed comparison with the existing group evaluator. Restoring the divergence subtraction fixed it. The code checks this identity before accepting each set.
- Use the [standard gates](EQUATION_TESTS.md). Every evaluation window has 24 chains alternating uniform and compressed starts, opposite-spin swaps, 80 retained every 64 proposals, no refreshes or chain deletions. The first bridge has a second window after 14400 steps without re-adapting past 4800. The same-seed controls deliberately continue adaptation. The larger of blocking and delete-chain SE is reported. The error bars do not include training randomness. A finite pressure grid and passed diagnostics cannot certify equilibration.
- Run **bash replay_first.sh** with the [branch environment](MODES.md#replay) to verify hashes, paths and averages, launch pressures, coefficient reconstructions, sampling diagnostics and decisions. Run **bash regenerate_first.sh** in a disposable checkout to rebuild the score arrays. Add **--sample** to regenerate evaluation draws, or **--train** to repeat training and sampling too. These operations overwrite outputs and may change hashes. CPU environment here used NumPy 2.3.5, SciPy 1.17.0, Numba 0.68.1, JAX 0.12.1 and Python 3.12.
- [first_state.py](first_state.py) exposes model(key, radius, flow=True, shape=True) on batches of 52 Cartesian coordinates in bohr with up spins first. Use ref for the conservative baseline with the physical refit, warm2 for neural continuation, shift2 for the new initializer after training. Set both switches false for native evaluations. [Independent tests](first/validation.json) on warm2 at 50 and shift2 at 42 checked a 958-dimensional directional derivative, analytic native kinetic energy against an automatic Hessian, and mapped sign, log and gradient against the forward calculation. Kinetic discrepancies were below $10^{-10}$ Ha/e. The original unsafe states stay suspended.
