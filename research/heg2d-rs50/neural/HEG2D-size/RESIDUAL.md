# Does the model already contain the correction?

[Next study — matched retraining and transfer at 26 electrons](ADJUST.md) · [Standard equation tests](EQUATION_TESTS.md)

[Prior result](STAR.md) · [Endpoint and size registration](https://github.com/jjoshua2/open-problems/commit/cef57af6ef606c5eec43eba9e2325087a7f14422) · [Cutoff registration](https://github.com/jjoshua2/open-problems/commit/17acb0f564f5d719715a1ae7895b590fd4fcc9e8) · [Reproduce](replay_residual.sh)

**Yes for the charge basis. Partly for the neural basis.** Removing the trained neural amplitude alone did not restore the Gaussian gain on any of seven balanced 26-electron tests. Refitting the neural output weights absorbed most of the imposed change in the kinetic metric. The remaining term generally cost energy. Keep the balanced model unchanged. For the smaller polarized family a tapered Gaussian gave a further gain on two fresh tests.

All energy contrasts are µHa per electron with one estimated sampling SE. A saving is reference minus candidate. These are within-state comparisons with fixed determinants. The new polarized cells contain 19, 21 and 31 particles. None is the 16-electron leaderboard instance. The balanced triangular 26 tests change density at fixed spin and geometry.

## 1. Exact redundancy, and a test of double counting

In [cell26.py](cell26.py) the input log amplitude contains $\sum_{k\in K_+}c_k(|\rho_k|^2-N)$. The proposed additional Gaussian is precisely the shift

$$
\Delta c_k=-\frac{a}{N}\exp(-q_k^2/4)\;\mathbf 1_{q_k^2<14.5(4\pi/26)},\qquad
q_k=r_s|k|,\quad a=.3195446656(r_s/30)^{3/2}.
$$

Thus the external feature and a change in existing shell coefficients have identical effects on weights, gradients, nodes and energies. The joint parameter change $(c,\lambda)\mapsto(c-t\Delta c,\lambda+t)$ leaves the total state unchanged. There is no gain in representational capacity from retraining a free copy of this feature alongside those shells. The statement is exact for the eight square coefficients and for freely adjustable **post-interpolation** triangular coefficients. It need not hold under constraints tying the two geometries to one interpolated source. Numerically, replacing the internal coefficients and removing the neural amplitude reproduced the corresponding external log shifts to below $10^{-10}$.

An optimized checkpoint can have nearly zero residual in an existing channel. The evidence below does not identify which part of the training history produced that cancellation. The architecture also contains spin-dependent Jastrow functions, backflow and a displacement term. A small gradient in one direction is not global stationarity.

### Turn off just the amplitude

[Bank](residual_bank.py) · [Scalar fits](residual_score.py) · [Predeclared test](residual/lock.md)

Use log change $xG+yU_{\rm NN}$, where G is the whole proposed Gaussian, $x=1$ applies it once and $y=-1$ removes just the neural amplitude. Preserve the nodal network, original charge terms, positions, map and all other factors. Reweight exactly within the finite sample. The mixed energy is quadratic per configuration. We minimized each normalized empirical curve on $[-3,3]$. Errors of the shift in optimum use paired delete-chain jackknife. Positive shift was the prediction if this layer had already supplied the missing Gaussian.

| Trial and radius | Cost at x=1 | Cost with neural amplitude removed, relative to its own x=0 | Preferred x intact | Change in preferred x on removal |
|---|---:|---:|---:|---:|
| [Triangle 8 at 16, fresh](residual/trishort16_8_results.json) | 4.46 ± 1.87 | 4.47 ± 1.95 | .023 | −.002 ± .022 |
| [Triangle 8 at 30](residual/trishort30_8_results.json) | 6.37 ± 1.28 | 7.38 ± 1.33 | .063 | −.064 ± .011 |
| [Triangle 8 at 42](residual/trishort42_8_results.json) | 9.15 ± 1.10 | 9.79 ± 1.15 | −.039 | −.039 ± .009 |
| [Triangle 8 at 50, fresh](residual/trishort50_8_results.json) | 9.72 ± .77 | 10.50 ± .78 | .000 | −.036 ± .007 |
| [Square 16 at 42](residual/metric_16_results.json) | 8.76 ± 1.42 | 9.30 ± 1.54 | −.179 | −.050 ± .026 |
| [Triangle 16 at 42](residual/tri42_16_results.json) | 6.02 ± 1.92 | 6.60 ± 1.93 | .015 | −.044 ± .016 |
| [Square 16 at 36](residual/dense_16_results.json) | 8.14 ± 1.12 | 8.30 ± 1.14 | −.175 | −.013 ± .012 |

Here 8 and 16 denote flow depth, all rows have N=26. The sign of the shift was opposite to the predicted effect in all seven point estimates. The existing scalar neural amplitude is weakly *anti*-aligned with the Gaussian in the kinetic metric. Reoptimizing its overall scale and the new coefficient on half the chains gave little extra held-out benefit over reoptimizing its scale alone.

### Refit the 64 output weights

[Code](residual_readout.py) · [Triangle 30](residual/trishort30_readout.json) · [Square 42](residual/metric_readout.json) · [Triangle 42](residual/tri42_readout.json)

Allow each hidden feature its own output update b. Use a single regularized kinetic step, holding hidden weights and nodes fixed. Let d be the energy derivative including weight response, and K the Gram matrix of log gradients after inverse-transpose transport, in energy units. Index zero is G, H the 64 hidden features. Write $B=K_{HH}+10^{-4}\lambda_{\max}(K_{HH})I$. Minimizing the regularized quadratic at fixed x gives

$$
b(x)=-\tfrac12B^{-1}d_H-xB^{-1}K_{H0},\qquad
\kappa=K_{00}-K_{0H}B^{-1}K_{H0}.
$$

The local free scalar is $-(d_0-K_{0H}B^{-1}d_H)/(2\kappa)$ clipped to ±1. A zero unregularized residual curvature signals an already spanned direction. For an exact dependence the projected derivative must vanish too. Drop the redundant feature in that case. This is a Schur complement of a standard variational metric. It approximates the energy curvature. See [Sorella](https://doi.org/10.1103/PhysRevB.71.241103) and [Toulouse and Umrigar](https://arxiv.org/abs/physics/0701039) for joint wavefunction optimization.

Train on chains with zero-based index mod 4 below 2 and evaluate on the other 12. Both subsets retain both starts. These are exploratory splits within previously examined ensembles. The compensation column changes only the readout by $-B^{-1}K_{H0}$ while adding G. The final column compares $x=1,b(1)$ against $x=0,b(0)$. These are actual reweighted costs.

| Held-out chains | Unregularized projected fraction of kinetic norm squared | Cost of adding G alone | Cost with compensation | Cost with both readouts refit |
|---|---:|---:|---:|---:|
| Triangle 8 at 30 | 86.55% | 7.75 ± 1.83 | 1.12 ± .53 | 1.96 ± .72 |
| Square 16 at 42 | 85.44% | 8.25 ± 2.40 | .99 ± .56 | Rejected |
| Triangle 16 at 42 | 85.59% | 6.44 ± 1.82 | 1.55 ± .89 | 1.99 ± .72 |

The projection fractions are computed on the training subset. With the ridge, residual fractions were .153 to .160. This concerns the available basis, not the fraction already in the trained wavefunction. The square readout-only training update gave held-out ESS .018 and peak mass .307, so its energy comparison is unusable. On triangle 42 the unconstrained-in-amplitude readout step alone lost 14.48 ± 7.05 despite passing gates. These one-step updates can overfit the derivative. They are not full-network retraining.

## 2. The size dip, the units and the spectral boundary

At fixed density $q=2\sqrt{\pi/N}|m A^{-T}|$ for integer reciprocal index m and unit-area basis A. The radius in bohr cancels. The 31-electron triangular mesh spans q from .68 to 2.47 on the retained band. The factor $e^{-q^2/4}$ falls from .89 to .22.

| Polarized triangle, radius 22 | Incremental saving at 8/8 |
|---|---:|
| [13](star/t22_gauss.json) | 8.10 ± 1.37 |
| [19](star/t19_gauss.json) | 3.03 ± 1.37 |
| [31, fresh](star/t31_gauss.json) | 7.37 ± 1.76 |

The 31 minus 19 difference is 4.35 ± 2.23. These points do not establish a monotone decline or an asymptotic plateau. A [constant control](residual/flat.json) was also allowed to fit its own multiplier in [0,1] on 12 chains, as was the Gaussian. On the other 12 the Gaussian won all six comparisons by .96 to 1.94, with some individual differences unresolved. Several optima hit the unit bound.

The outermost 19-electron shell is very near the imposed cutoff. At 22 the energy derivative on this shell started negative and became more negative after adding G. We [screened seven alternatives](residual_edge.py) on the six existing cells, then locked one before sampling two new cells. Multiply **only the added Gaussian** by

$$
W(y)=1-\max(0,2y-1)^2,\qquad y=q^2/q_{\max}^2<1.
$$

Use zero outside the band. This preserves the low modes and brings the value continuously to zero. Its derivative jumps at the cutoff. All finite modes leave the radial cusp slope alone.

| Fresh polarized case | Original Gaussian vs base | Additional saving from W | W times Gaussian vs base |
|---|---:|---:|---:|
| [Triangle 19/30](residual/t19r30_edge.json) | 6.01 ± 1.51 | 1.92 ± .60 | [7.93 ± 1.21](residual/t19r30_vsbase.json) |
| [Square 21/22](residual/s21_edge.json) | 4.32 ± 1.48 | .77 ± .41 | [5.09 ± 1.23](residual/s21_vsbase.json) |

Both sign tests passed. The square increment alone is marginal. Applying a taper to the existing reciprocal residual as well lost 3.69 ± 1.85 and .51 ± 1.25 respectively for the smooth control. Neither new cell was used to choose W.

## 3. Does the 4/3 law hold?

[Locked forecasts](residual/endpoints.json) · [Statistical audit](residual/slope.json) · [All polarized cells](residual/all.json)

Use I for the 4-to-8 motion–amplitude interaction only. The original 26-electron triangular discrepancy at 30 is 2.08 estimated SE. The 30–42 exponent $1.4175\pm.0522$ uses this very same point. Those are dependent diagnostics. Holding this neural model fixed, compare the original $150(10/r)^{4/3}$ formula with a power fitted to the old 30 and 42 values. Both forecasts were recorded before the following draws.

| Independent radius | Original 4/3 | Old two-point fit | Measured I |
|---|---:|---:|---:|
| [16](cell/trishort16_results.json) | 80.16 | 86.95 | 81.39 ± 1.36 |
| [50](cell/trishort50_results.json) | 17.54 | 17.29 | 17.37 ± .19 |

The independent 16–50 slope is **1.3555 ± .0175**, 1.27 estimated SE above 4/3. Anchoring 4/3 to the old 42 value barely changes the predictions. The steeper forecast misses 16 by 4.08 destination SE, falling to 1.37 after propagating the errors of both training points. With the induced covariance across predictions its two-point chi-square is 2.58 for two degrees of freedom. Neither power is ruled out by this pair alone. A free fit to all four balanced triangular points gives 1.361 ± .017.

**Absolute calibration is a separate problem.** In the 12 admitted polarized tests the locked absolute formula has log-space chi-square 36.86 on 12 degrees of freedom. The largest standardized residuals were +3.77 at square 9/30 and +3.46 at triangle 19/30. All still satisfy the engineering tolerance ±3 µHa/e. The tolerance is too broad to establish statistical agreement. A common fitted normalization at fixed 4/3 gives 20.51 on 11 degrees of freedom. Freeing both gives 16.41 on 10 with exponent 1.299 ± .017, but mixes geometry and density.

For a cleaner slope, allow one intercept per particle count and geometry. Center log radius and log I at their weighted means within each cell, weighting by $(I/\mathrm{SE})^2$. Only cells with repeated densities contribute. The square 13, triangle 13 and triangle 19 slopes are 1.331 ± .022, 1.297 ± .036 and 1.196 ± .070. Their shared within-cell slope is **1.313 ± .018**. The difference in direction from the 26 fit argues against replacing 4/3 everywhere with 1.417. Use a cell-specific reference for precision forecasts. The fits are retrospective, with first-order log errors, independent ensembles and fixed input parameters. Estimated SE, model selection and finite-size variation limit the interpretation of chi-square.

## 4. Which earlier claims should be weaker?

**Combined pricing.** [Delete-chain audit](residual/price.json) of the nine flow lengths at 42, keeping all lengths from a chain together. For each length the signed error in combined saving is the sum of spectral, pair and interaction errors. Average observed minus predicted errors were

| Geometry | Spectral | Pair | Interaction | Combined | Combined mean absolute error |
|---|---:|---:|---:|---:|---:|
| Square | +1.646 | −1.471 | −.207 | −.031 | .521 |
| Triangle | +1.710 | +.438 | −.381 | +1.766 | 1.766 |

The square success depended on cancellation. The triangle missed low at every length. The change in signed bias is +1.80 ± 1.20, with most of the shift in the pair term. Nine lengths are correlated. The original tolerance passed, but calling the combined estimate geometry independent is unjustified.

**Rank.** At an optimum of a quadratic energy $E(x)=\|x\|^2/2$, the derivatives of the two one-axis savings for displacements d and e are $-d$ and $-e$. The interaction derivative vanishes. Choosing orthogonal d and e of equal length gives two equal singular values, even at the optimum. Near cancellation of d and e, or small response of the joint saving, adds a real constraint. The rank alone cannot distinguish such mechanisms.

On the [31 triangle](residual/t31_polar.json), reversing the Gaussian raised energy by 21.69 ± 1.68. It increased the norm of the final-corner shell derivative from 83 to 191. The leading squared singular fraction stayed at .9981. On the [19 triangle at 22](residual/t19_polar.json) the constant control lost 60.92 ± 4.58 while the fraction was .9913. These show low rank away from stationarity for these particular perturbations. The quantitative shell prediction deteriorates on large perturbations. This remains an observation about the chosen pair of trial directions.

**Kinetic prediction.** [Noise audit](residual/noise.json) of the six individual forecasts from [STAR](STAR.md). A perfect predictor compared against noisy destination measurements would have expected mean absolute discrepancy $\sqrt{2/\pi}\,\mathrm{mean}(\mathrm{SE})=1.82$ under a Gaussian approximation. Including independent source uncertainty gives 2.69. The observed 1.87 is at the destination noise scale. The improvement over fixed ratios is 1.55 with a rough delete-chain SE of 1.57 when the same source chains are deleted together across forecasts. The absolute value is nonsmooth, so this is a resolution diagnostic. The exact divergence identity still holds. A precise percentage improvement in generalization is unestablished.

## Reproduction and limits

Use the [branch environment](MODES.md#replay) and run **bash replay_residual.sh** in this directory. This verifies manifests and recomputes the analyses from archived banks, including optimizer steps and sampling flags. For regeneration use **bash regenerate_residual.sh** in a disposable checkout, with **--sample** to repeat the five new draws. Rebuilding overwrites arrays and can change hashes. The old 7-electron rejection and failed long-guide experiments remain excluded.

Each new ensemble has 24 chains, alternating uniform and .14-compressed starts, 4800 adaptive warmup, then 80 retained at stride 64. Mixed spins include swaps. No refresh, retries or chain removal. Require movement, split rank and folded R-hat ≤1.05, start and time discrepancies ≤3 combined SE, weight ESS fraction ≥.15, maximum chain mass ≤.25 and negative compression screens through .04. Energy contrasts use the larger of block and delete-chain SE. Numerical checks include sampler agreement with independent JAX derivatives, symmetry and Ewald tests. The 64-weight ablation is an explicitly limited readout refit. It does not test hidden-layer, nodal or complete neural reoptimization.
