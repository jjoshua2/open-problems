# Predicting the three-body response and alternating amplitudes with orbitals

[Results](data/summary.json) · [Square evaluator](evaluator.py) · [Parameters](square.json) · [Single-electron moves](moves.py) · [Reproduction](replay.sh) · [Earlier correction](../exchange/README.md)

## What follows from the Hamiltonian?

The first-principles result here is an equation for the **state-dependent response**. It explains why a term linear in $r_s$ appears. The numerical prefactors $2/(d+1)$ and $1/(d+1)$ remain useful initial values for the previous normalization. Both fail as universal constants. The [analytic backflow and three-body literature](https://doi.org/10.1103/PhysRevE.68.046707) motivates looking at gradients of the pair amplitude.

Use $x=R_{\rm bohr}/r_s$, a real parent $\psi=D e^U$ with pair log amplitude $U=\sum_{i<j}u_{ij}$ and determinant product $D$ evaluated on backflow coordinates. The total energy per electron has kinetic operator $-K\Delta$ with $K=5\times10^5/(N r_s^2)$ in µHa/e. Write $V$ for the scaled Ewald potential energy in those units. For a positive multiplier $e^v$, integration by parts on the torus gives the exact identity

$$
E[v]=\frac{\langle e^{2v}(E_L+K|\nabla v|^2)\rangle}{\langle e^{2v}\rangle}.
$$

All expectations use the old squared wavefunction. Thus for $v=\theta^T F$ the exact half-gradient is $b=\operatorname{cov}(F,E_L)$. The kinetic metric is $G=K\langle\nabla F\cdot\nabla F^T\rangle$. The quadratic cost approximation $2b^T\theta+\theta^TG\theta$ omits $2\langle(E_L-E)(v-\langle v\rangle)^2\rangle$ at second order. Its optimum is a local update. Exact finite steps require the reweighted identity or new sampling.

### Where the strength comes from

Define $f_{ij}=\nabla_i u_{ij}$ and $T_U=\sum_i\sum_{j\ne k;\ j,k\ne i} f_{ij}\cdot f_{ik}$. On each configuration away from the nodes,

$$
E_L=V-K\left(\Delta U+\sum_{i,j\ne i}|f_{ij}|^2\right)-KT_U
-2K\nabla\log|D|\cdot\nabla U-K\frac{\Delta D}{D}.
$$

In particular, if $U=\sqrt{r_s}U_0$ in the bulk, then $T_U=r_s T_{U_0}$. For any **fixed** projected feature $F$, its contribution to the metric step is exactly

$$
\lambda_{\rm triple}=r_s\frac{\operatorname{cov}(F,T_{U_0})}{\langle|\nabla F|^2\rangle}.
$$

This gives the sign convention and explicit density factor. The measure, the pair shape, and other sources can vary with density. Neither the overlap nor the full coefficient is constrained by a short-distance cusp. At fixed scaled parent the exact metric step is affine in $r_s$, because $V/K$ is linear in $r_s$. A pure proportionality needs further cancellations. If the parent already contains this correction, the remaining optimal step can shrink to zero.

[force.py](force.py) computes the terms from the original pair functions including charge and spin Fourier modes. Each entry below is $-\operatorname{cov}(F,E_{\rm term})/G_{FF}$ at the original projected shape. These are overlapping estimates with correlated errors, **not energies**. The full bank at 64/30 first gave 11.59 from triples and 9.82 total. The consistent comparison below takes every second retained sample in every bank.

| Fluid | Potential + radial kinetic | Distinct triples | Mixed | Determinant | Total | Rule |
|---|---:|---:|---:|---:|---:|---:|
| TRI64/30 | −1.16 | +11.79 | −0.07 | −0.68 | 9.88 ± 0.22 | 10 |
| Square 74/30 | +1.52 | +8.68 | +0.11 | −0.57 | 9.74 ± 0.20 | 10 |
| Square 114/30 | +2.98 | +7.87 | −0.07 | −0.73 | 10.04 ± 0.37 | 10 |
| Cube 54/60 | −3.15 | +20.75 | −1.13 | +0.37 | 16.84 ± 0.43 | 15 |
| Cube 54/90 | −7.13 | +31.43 | −1.39 | +0.82 | 23.73 ± 0.65 | 22.5 |
| Cube 54/120 | −12.31 | +42.67 | −2.02 | +1.29 | 29.62 ± 0.80 | 30 |

At 54/90 the triples alone overshoot substantially. At 114/30 they undershoot. The small combined determinant contribution on these fluids suggests a cheaper predictor.

### Two coefficients from a small variational equation

Keep the ten pair features $P$ fixed. Put $u=x_{ij}/R$, $t=|u|^2$ and $w=(1-t)_+^p$. The two vector fields per bond are $h_0=uw$ and $h_1=uw(t-.42)$. Let $Y_{ab}$ be the sum of products of these fields at a common center with all repeated neighbors removed. Then

$$
F_a=X^T Y,\quad X=(q^2,2q,1)^T,\quad q=.42-a,\quad Y=(Y_{00},Y_{01},Y_{11})^T .
$$

Eliminating $P$ gives $b_e=b_Y-G_{YP}G_{PP}^{-1}b_P$ and $S=G_{YY}-G_{YP}G_{PP}^{-1}G_{PY}$. With $B=b_e^TX$, $Q=X^TSX$,

$$
\boxed{2B'Q-BQ'=0,\qquad a=.42-q,\qquad\lambda=-B/Q.}
$$

The leading fifth powers cancel. Choose the real solution maximizing $B^2/Q$ and check the limiting pure first field. The implementation regularizes $G_{PP}$ by 0.006 of its diagonal and adds $0.006G_{YY}$ to $S$. This corresponds to regularizing the reduced single feature. This simultaneous solution differs slightly from measuring a single fixed projected force in the preceding table.

One can predict $b$ using only $V$, pair derivatives and positions already sampled from the parent. The scalar approximation uses

$$
\widetilde b=\operatorname{cov}\left(F,V-K(\Delta U+|\nabla U|^2)\right).
$$

It drops the last two terms of the local energy decomposition. An independent rearrangement uses integration by parts and drops only the covariance of $-K\Delta D/D$. It gives $\operatorname{cov}(F,V+K|\nabla U|^2)+K\langle\nabla F\cdot\nabla U\rangle$, exact when the determinant is a free kinetic eigenstate. On these backflow parents this version can be noisier. [reduced.py](reduced.py) compares both with the full and triple-only calculations. No new determinant derivatives are needed for the scalar predictor. Sampling the parent still requires its wavefunction.

### Tests that distinguish a physical law from a useful fit

[shape.py](shape.py) changes the radial cutoff and power on the same coordinates and keeps the pair span fixed. The quoted uncertainties are leave-one-chain-out SEs, conditional on the basis and ridge.

| System | $R$ | $p$ | Fitted $a$ | Fitted strength | Quadratic gain |
|---|---:|---:|---:|---:|---:|
| TRI64/30 | 3 | 3 | 0.658 ± 0.011 | 9.99 | 56.04 |
| TRI64/30 | 3.25 | 3 | 0.508 | 15.70 | 52.86 |
| TRI64/30 | 3 | 4 | 0.953 | 6.10 | 57.66 |
| Cube 54/90 | 3 | 3 | 0.509 ± 0.005 | 22.79 | 25.46 |
| Cube 54/90 | 2.75 | 3 | 0.670 | 14.80 | 27.75 |
| Cube 54/90 | 3 | 4 | 0.580 | 27.05 | 28.06 |

A root beyond the cutoff has no sign change in support. Even with the original basis, 54/60 gives $a=0.542\pm0.006$ and 54/90 on the pinned crystal gives $0.706\pm0.012$. The first smoothed minima of the fluid pair distributions at TRI64/30 and cube 54/90 are near 2.67 and 2.55 in scaled coordinates. The fitted zeros are 2.43 and 2.14. This rules out literal equality with the minimum. The estimates use 0.02 bins, Gaussian width 0.07 and selected centers, with no precision claim for the position of a shallow minimum. A rescaling $h\mapsto c h$ also changes $\lambda\mapsto\lambda/c^2$ exactly.

A useful transport equation follows. For a new set of projected features $Y'$ and an old fitted correction $v$, set the new linear term to $-K\langle\nabla Y'\cdot\nabla v\rangle$ and solve the same quartic. For instance, at 54/90 and $R=2.75$ this predicts a quadratic gain of 27.20 compared with 27.75 from refitting and 24.48 from blindly keeping both constants. See the `geometry_score` columns. This transports the represented function in the kinetic metric.

### Separate chain validation

[predict.py](predict.py) uses the first half of the chains to choose the shape and the pair projection. It measures the projected update on the other half, without an independent pair refit. The comparison includes 11 archives, four beyond the initial seven-source analysis. The feature family and the simple rule were developed with prior access to parts of this archive. This is internal cross-validation.

| Held-out system | Original rule | Scalar predictor | Full predictor |
|---|---:|---:|---:|
| Square 26/30 | 83.18 | 83.80 | 84.75 |
| Square 114/34 | 58.99 | 59.32 | 59.41 |
| Cube 54/75 | 32.75 | 33.50 | 33.40 |
| Cube 54/100 | 22.67 | 22.54 | 22.60 |
| Square 114/30 | 60.63 | 58.64 | 60.40 |

These are predicted quadratic energy savings in µHa/e, not direct changes in energy. Relative to the estimated full predictor the rule had a 100.10% median and 98.02% minimum, the scalar method 99.71% and 97.09%. Ratios can exceed 100% because the comparator is fitted on different chains. The full reweighted estimates are less stable. In particular 114/34 has ESS fractions 0.07–0.09. At 114/30 the scalar estimate loses about 8 µHa/e against the simple rule in the importance calculation. The simple rule remains a good starting point on comparable fluids. The conditional equation is more useful when the basis, density or parent changes appreciably.

## A full quadrupole and three alternating rounds

The earlier **frozen** formula was charge-only in its angular term. The fitted 20-coefficient variant already contained the spin dipole and its cross terms. A radius-three cutoff in a 14-electron cube also exceeds half the side length, so the standalone 14-electron results depend on a choice of image handling. The 54-electron cubic tests here fit inside half the box.

For each bond let $W=w\,(1,t-.42,\sigma_i\sigma_j,\sigma_i\sigma_j(t-.42))$, interpreted as a scalar $w$ times a four-component vector. For degree one use $u$, for degree two use $u u^T-tI/d$. Sum the four weighted harmonics around each center. Contract each pair of summed harmonics, subtract the repeated-neighbor contribution and sum over centers. Each degree has ten symmetric coefficients. The new block adds these 20 angular terms and ten smooth pair terms to the previous **fixed** correction. Its centered log argument uses the same order-two gate as the earlier study with scale 2. The short-range cusp and particle symmetries are preserved.

[Feature screening](features.py) fits on the first half of the chains and scores on the second, with an exact integration-by-parts reweight for positive amplitudes. Each comparison refits the same radial and dipole terms. In this table a gain is the **extra** reduction compared to refitting just those terms. Positive means the quadrupole helped. The last column includes both radial shapes, charge, spin and cross terms. These columns are correlated.

| System | One charge quadrupole | Charge + spin | Full degree two |
|---|---:|---:|---:|
| Square 74/30 | 1.53 ± 0.14 | 1.89 ± 0.23 | 2.89 ± 0.32 |
| Square 114/30 | 0.80 ± 0.33 | 1.28 ± 0.28 | 1.76 ± 0.44 |
| TRI64 fluid/32 | 0.82 ± 0.10 | 0.75 ± 0.18 | 1.48 ± 0.27 |
| TRI64 crystal/32 | 0.85 ± 0.10 | 2.53 ± 0.18 | 4.69 ± 0.25 |
| Cube fluid 54/75 | 0.87 ± 0.09 | 0.93 ± 0.14 | 1.43 ± 0.23 |
| Cube fluid 54/90 | 0.66 ± 0.14 | 0.68 ± 0.15 | 1.71 ± 0.28 |
| Cube crystal 54/90 | 0.86 ± 0.03 | 0.90 ± 0.06 | 1.59 ± 0.08 |
| Cube fluid 54/100 | 0.48 ± 0.09 | 0.47 ± 0.14 | 1.06 ± 0.21 |

The simplest charge quadrupole has a negative coefficient in all nine screened fluids. It flips from −2.17 to +2.72 between the fluid and crystal at 54/90. Use a response solve in crystals. The new block was also tested by direct sampling, with the same sign and full derivative checks. The separate one-channel values are screens only.

### What the alternating optimization bought

[alternate.py](alternate.py) makes one linear-method update using central differences of the **signed wavefunction and its Hamiltonian product**. The dimensionless parameter step for the tangent calculation is 0.0004. A generalized eigenproblem uses an overlap metric, a symmetric Hamiltonian estimate, a diagonal stabilizer, and a trust limit. The fluid has six compact polynomial backflow variations with zero derivative at contact. The 3D fluid additionally has one long-wave charge and one spin mode. The crystal varies its common orbital localization. These steps can move the nodal surface. They do not demonstrate a change of nodal topology.

Each orbital step is followed by a gated response update of the 30 new amplitude coefficients using the reweighted distribution and local energies of the changed orbitals. The ungated metric preconditions the exact gated gradient. Each round then draws new chains. There are three rounds even if the last step looks unfavorable. All parent pair and earlier patch coefficients stay fixed. A wider model or a longer search could improve these results.

[compare.py](compare.py) estimates the differences on an equal mixture of the untouched second half of the old bank and independent endpoint chains. It solves for the relative normalization using the two logistic overlap averages, checks local energies against the saved values and recomputes the normalization in each chain jackknife. The intermediate state and orbital/amplitude swaps are also evaluated on this common mixture. Endpoint effective weight fractions are about 0.88–0.96 before chain correlation. These are finite-sample ratio estimates. The crystal numbers in this table are **pinned**. Projection is done separately below.

| Parent | New block at old orbitals | Three rounds after block | Combined |
|---|---:|---:|---:|
| Square 74/30 | 4.29 ± 0.59 | 2.24 ± 0.89 | 6.53 ± 0.67 |
| Square 114/30 | 1.61 ± 1.53 | 3.65 ± 1.10 | 5.26 ± 1.09 |
| TRI64 fluid/30 | 2.53 ± 0.50 | 2.25 ± 0.78 | 4.78 ± 1.07 |
| TRI64 crystal/30 | 4.73 ± 0.87 | 5.25 ± 0.79 | 9.98 ± 1.30 |
| TRI64 fluid/32 | 2.33 ± 0.37 | 4.11 ± 0.45 | 6.44 ± 0.53 |
| TRI64 crystal/32 | 4.58 ± 0.45 | 3.92 ± 0.59 | 8.50 ± 0.91 |
| Cube fluid 54/90 | 2.00 ± 0.28 | 0.97 ± 0.31 | 2.97 ± 0.35 |
| Cube crystal 54/90 | 1.32 ± 0.16 | 1.93 ± 0.13 | 3.25 ± 0.20 |

The effect is conditional. At TRI64/32 crystal, switching orbitals alone saved 0.31 ± 0.90 and switching amplitudes alone cost 2.37 ± 0.29. Combining them saved 3.92 ± 0.59. On the fluid the same three comparisons are +2.03 ± 0.59, −0.87 ± 0.42 and +4.11 ± 0.45 in savings. These swaps quantify interaction within the chosen parameterization. They are not an independent amplitude-only optimization with an equal budget. In 3D the fluid orbital change on its own saved 1.03 ± 0.19 and the remaining amplitude change gave −0.06 ± 0.18. On both square cells some late steps were statistically unresolved. There is no evidence of monotone improvement or convergence to the exact state.

## Recommended square candidates

Place [evaluator.py](evaluator.py) and [square.json](square.json) together. These two files contain the complete balanced-spin square wavefunctions including the parent. NumPy uses double precision. Coordinates are in bohr with the spin-up block first.

```python
from evaluator import make_square
sign, logabs = make_square("alt114_30")(x_bohr)
```

Use `alt74_30` for the other final state. `q74_30` and `q114_30` are the intermediate states before alternation. Absolute energies in µHa/e below come from ordinary direct local energies. Each result pools two independent runs equally, 20 × 896 after 3400 warmup with stride 6 and 24 × 1024 after 4200 with stride 7. All reported errors are one Monte Carlo SE conditional on model choice.

| State | First endpoint | Repeat | Mean | Saving vs previous research state |
|---|---:|---:|---:|---:|
| 114/30 | −31872.16 ± 1.26 | −31874.31 ± 0.82 | **−31873.23 ± 0.75** | 7.77 ± 0.91 |
| 74/30 | −31892.88 ± 1.17 | −31891.35 ± 0.87 | **−31892.11 ± 0.73** | 7.40 ± 1.73 |

The first value to verify is 114/30. Both endpoints pass the 2 SE start, time and kinetic consistency checks. The intermediate 114 run before alternation had a −3.27 SE time split and the first training round had a +2.16 SE kinetic difference. The 74 repeat has a +2.99 SE direct versus Jackson–Feenberg kinetic discrepancy. This is a recurring warning at that size. The direct parent comparisons and the paired estimates above share data. They should not be averaged together.

The differences against the separate entrant estimates are 46.65 ± 9.51 below [PR 141](https://github.com/quantum-many-body-leaderboard/open-problems/pull/141) and 18.61 ± 8.63 below [PR 95](https://github.com/quantum-many-body-leaderboard/open-problems/pull/95), assuming independent statistical errors across protocols. Independent JAX and leaderboard verification are outstanding. No submission or PR edits were made.

As a check on the 74 result, [balance.py](balance.py) uses the final backflow but analytically integrates out both smooth angular blocks. The integrated energy minus the direct estimate is +1.11 ± 1.21 in the first run and −1.15 ± 0.93 in the repeat. This supports the new derivative implementation. It leaves the general kinetic warning open.

## How the finite-cell picture changed

Both 2D competitors use the same TRI64 half twist, and both 3D competitors use the same 54-electron periodic cube. The crystal energy uses the earlier signed total-momentum projection. No comparison here uses a labeled harmonic crystal or compares different particle counts. At 30 and 32 the two 2D families were trained independently. At 31, 33 and 34 we kept the changes learned at 32 fixed and substituted the original interpolated parameters for that density. In 3D we trained both at 90.

| System | Fluid | Projected crystal | Crystal minus fluid |
|---|---:|---:|---:|
| TRI64/30 | −31894.23 | −31889.70 | +4.53 ± 1.76 |
| TRI64/31 | −30937.82 | −30939.31 | −1.49 ± 2.11 |
| TRI64/32 | −30040.27 | −30044.70 | −4.44 ± 1.17 |
| TRI64/33 | −29190.83 | −29201.01 | −10.18 ± 1.55 |
| TRI64/34 | −28391.05 | −28405.74 | −14.70 ± 1.50 |
| Cube 54/90 | −8460.21 | −8462.76 | −2.55 ± 0.47 |

The 31 ordering is unresolved. The trial crossover lies between about 30 and 32, subject to model bias. It is sensitive to how the crystal is treated. The 32 projection saving went from 12.26 ± 0.16 after adding the new block to 10.30 ± 0.16 after the orbital and amplitude changes. Applying the pinned improvement directly to a projected energy would therefore overstate the benefit. The charge peak on the 32 fluid is about 1.35 and on the pinned crystal 7.07 for these specific wavefunctions.

The first final fluid at 30 had +2.17 SE time and +2.46 SE kinetic differences, and the 32 fluid had +2.35 SE kinetic difference. The 33 crystal had a +3.73 SE starting-group difference. Longer repeats cleared these split warnings, with noisy kinetic estimates, and were included at equal weight. The first two 3D crystal training rounds also had about −2.1 SE starting-group differences. See all flagged rows in [summary.json](data/summary.json). This procedure cannot exclude common bias, and selection of follow-ups was exploratory.

### Open-shell control at 32

Two equal-energy plane-wave pairs at the half-twisted frontier are related by reflection. Label the choices A and B. [front.py](front.py) samples AA and AB separately after the final update. [parity.py](parity.py) evaluates all four products AA, BB, AB, BA on both sets of chains. Symmetry provides the reflected and spin-exchanged samples. The individual signs enter explicitly. We also checked the pointwise product relation AA × BB = AB × BA. A bounded bridge determines the relative normalization of the two orbits. The Hamiltonian matrix is symmetrized over both group operations.

Relative to AA the AB product costs 2.50 ± 1.19. The odd AA minus BB combination saves **0.64 ± 0.26**. The even combination costs 0.63 ± 0.26 and the fitted even-sector mixture costs 0.45 ± 0.43. These are correlated screening results on one shell. The selected odd candidate needs fresh verification. The data give little support for this small set of occupations alone closing the 32 energy gap.

### What remains of the spin signal?

The [local test](order_check.py) uses the same conditioning as the earlier work. Among the six nearest neighbors, $p$ share the central spin. For $p=2,4$, subtract the conditional free-determinant probability of an opposite minority pair on the ring. The contrast is the $p=4$ residual minus the $p=2$ residual. At 32 the two final fluid runs give +0.680 ± 0.291 and +0.526 ± 0.283 percentage points. The pinned stripe crystal gives −12.71 ± 1.30 pp. The sign and size distinguish the chosen trial families. The crystal spin coloring itself strongly constrains this observable.

The twofold variable $A$ is the signed average of $e^{2i\theta}$ on the two minority bonds, with positive sign for $p=2$. Set $R=A-\mathbb E_{\rm free}[A\mid\text{geometry, exterior spins},p]$. We now calculate both $\langle R_i A_j^*\rangle_c$ and $\langle R_i R_j^*\rangle_c$. Every connected estimator uses the same distance and spin selection for both marginal means and the product, taking the real part. These subtractions are diagnostics. The references for the two neighborhoods depend on each other's exterior spins. Subtracting them does not construct an exact independent null model.

| Fluid | Local contrast (pp) | Connected sixfold | Spin axes | One end adjusted | Both ends adjusted |
|---|---:|---:|---:|---:|---:|
| 31 | +0.57 ± 0.29 | 216 ± 141 | −899 ± 431 | −397 ± 246 | +180 ± 203 |
| 32 | +0.60 ± 0.20 | 181 ± 81 | −1212 ± 215 | −625 ± 144 | −183 ± 146 |
| 33 | +0.79 ± 0.29 | −48 ± 117 | −1004 ± 352 | −787 ± 267 | −536 ± 212 |
| 34 | +1.17 ± 0.30 | 63 ± 113 | −748 ± 560 | −70 ± 423 | +282 ± 377 |

All distant entries are multiplied by $10^6$ and use disjoint neighborhoods with centers more than $6.6r_s$ apart. The two-sided 32 signal is only 1.26 SE from zero. The 33 row warrants a replication. At 34 the local contrast has changed appreciably relative to the earlier fitted model, while the distant charge signal is weak.

[Distance bins](distance.py) at 32 have connected sixfold values 633 ± 168, 217 ± 69, 218 ± 83 and 95 ± 123 in the same units over 4–5.2, 5.2–6.6, 6.6–7.6 and above 7.6. The connected spin axis stays negative over these bands, but the two-sided residual changes from positive to negative and each individual estimate overlaps zero at two SE. The available distances are too short for a reliable long-distance exponent. A single cell, selected occupation, multiple observables and model-dependent trial energies cannot establish a distinct phase. The decisive next comparison is the same diagnostics and energy budgets on multiple commensurate sizes and twists, including a state explicitly allowed to sustain orientational order without a lattice.

## Cost and checks

The full quadrupole costs $O(N^2)$ per all-electron evaluation. [quad.h](quad.h) analytically differentiates the degree-two solid harmonic. Only the center derivative contributes a cross term for distinct neighbors. [moves.py](moves.py) caches the summed dipoles and quadrupoles. Under a single-electron move the dipole updates at opposite ends have opposite signs and the quadrupole updates have equal signs. Subtract twice the change of the incident self-products. This gives $O(N)$ time and storage for the new block alone. The parent determinant and earlier correction are separate.

Run `python response/check.py` from the research directory for NumPy-only checks. On 180 sequential moves through 128 particles, maximum log or log-ratio disagreement was below $6\times10^{-15}$. The four square states match native signs and logs within $5\times10^{-12}$ on the archived checks. All tested compressions lowered the log amplitudes. Full derivative comparisons, chain summaries and per-iteration parameters are in [data](data/). [replay.sh](replay.sh) gives the sequence for a disposable checkout with NumPy, SciPy, a C++17 compiler and OpenMP. Work was run in stages using existing earlier banks. The complete cold replay has not been tested. No sampled configurations or compiled libraries are included.

