# Smoothing, refitting and testing a kinetic guide

[Spin response at 30–33](response.md) · [Frozen trial functions](trial.py) · [Weights](weights.json) · [Numerical records](data/) · [Replay](replay.sh)

These are internal VMC estimates. Energies and positive savings are in µHa per electron. We held the existing nodes fixed for each amplitude trial and separately screened new displacements. The direct runs use independent seeds. Paired gains use the exact positive-factor energy identity in [the previous study](../spectra/README.md), estimated by ratios of sample means. Quoted errors measure sampling variation across chains, conditional on fitted coefficients. They omit model selection, incomplete equilibration and systematic error.

## Which states to verify

| Trial | Direct energy | Reference | Paired saving | Checks |
|---|---:|---|---:|---|
| [74/30 P30](data/P30S74.json) | −31907.80 ± 1.08 | extended 74 | [1.25 ± 0.43](data/verifyP30S74.json) | Pass, start split 1.86 SE |
| [114/30 P30](data/P30S114.json) | −31891.56 ± 1.02 | extended 114 | [1.83 ± 0.22](data/verifyP30S114.json) | Kinetic 3.26 SE |
| [114 repeat](data/repeatS114.json) | −31892.62 ± 0.56 | extended 114 | [1.76 ± 0.18](data/verifyrepeatS114.json) | Kinetic 3.60 SE |
| [54/90 D50](data/D50B90.json) | −8464.18 ± 0.40 | Dsoft repeat | [1.22 ± 0.24](data/verifyD50B90.json) | Pass |
| [54/90 U58](data/U58B90.json) | −8464.46 ± 0.30 | Dsoft repeat | [1.94 ± 0.30](data/verifyU58B90.json) | Pass |
| [54/90 profile](data/profileB90.json) | **−8465.02 ± 0.42** | Dsoft repeat | [2.01 ± 0.28](data/verifyprofileB90.json) | Pass |

Pass means that the time, start and kinetic diagnostics each have magnitude below two estimated standard errors. Paired savings are the arithmetic mean of the forward result on the last eight reference chains and the reverse result on fresh trial chains. The two 114 rows share the forward sample. Dsoft has its own [earlier sampling qualifications](../spectra/README.md). Prefer the direct comparisons below. The priority for independent verification is profileB90, followed by P30S74. Keep P30S114 as a diagnostic candidate.

### Portable use

Run from research/heg-periodic-fields with PYTHONPATH set to `spinfit:spectra:joint:response:exchange`. Use float64, Cartesian bohr and spin-up electrons first.

```python
from trial import make_square, factor, weights
f = make_square(74)
sign, logabs = f(X)
# For the 3D candidate add one outer term to the Gaussian + backflow parent
term = factor(weights('profileB90'))
delta_log = term(X54.reshape(54, 3) / 90)
```

Both functions accept an array backend via `xp`. The complete 3D native parameters are in [profileB90](data/profileB90.json). Use `model(initcase('B90'))` from [run.py](run.py) with that vector. The underlying state has the earlier Gaussian and −0.50 compact displacement. Replace the Dsoft multiplier. Stacking two final multipliers would double count. The portable 3D function supplies only the last multiplier.

[Cache](updates.py) updates charge and spin densities and the two vector fields exactly per electron move in $O(N+M)$ operations for $M$ reciprocal representatives. At fixed physical cutoff $M$ grows linearly in volume. Determinant work is separate. [Tests](data/portable.json) cover 160 accepted and rejected proposals per variant, including stress tests with random spin weights. The two complete square logs and all 3D outer factors agree with native values to better than $10^{-10}$. NumPy and native C++ were tested. Independent JAX, leaderboard and clean end-to-end replay checks are outstanding.

## Why the coefficient changes

Use the previous [Padé field](../spectra/pade.py) and 31 local features. Reuse sine and cosine phases for charge and spin in [modes.cpp](modes.cpp). Sum $|\rho|^2/N-1$ once per reciprocal pair, resolve the first 16 shells individually and bin later ones in widths of 0.24. At cutoff 4.5 this gives 25, 27 and 17 columns per channel for 74, 114 and 54. The 114 square has 288 half-wavevectors at this cutoff. Shell counts and wavevector counts are different.

Let $F$ denote centered features and $L(t)=\operatorname{asinh}(w_0+F^T t)$ the final log multiplier. Preserve the training mean $w_0$ when changing parameters. On reference samples the exact energy of a positive update $u$ has numerator $\langle e^{2u}(E_L+K|\nabla u|^2)\rangle$ and denominator $\langle e^{2u}\rangle$, where $K=5\cdot10^5/(Nr_s^2)$. At the old state the score is $O_i=L' F_i$. Its spatial derivative is

$$
\nabla O_i=L'\nabla F_i+L''F_i\nabla(F^T t).
$$

The first derivative of energy is $2b$ with $b_i=\operatorname{cov}(E_L,O_i)$. Use $G_{ij}=K\langle\nabla O_i\cdot\nabla O_j\rangle$ as a positive curvature approximation. The true Hessian has additional local-energy covariance terms. This construction keeps the change in slope of the old asinh. To replace a field while fitting the others, write $t'=v+Ua$ with the old field removed in $v$ and the new field fixed at a chosen $\lambda$. For a diagonal penalty $R$ on the remaining adjustment,

$$
a=(U^T G U+R)^{-1}U^T[G(t-v)-b].
$$

This step projects the **old function** into the new span. Reusing the same bare coefficient when removing a Gaussian envelope gave large losses in 3D. Since $v$ is affine in $\lambda$, two solves give the whole path $t'(\lambda)=t'_0+\lambda d$. Cache the three values and six gradient inner products for $t,t'_0,d$ per sample. Minimizing the exact empirical ratio along the path then costs only linear time in sample count per scalar evaluation. [Implementation](profile_fit.py).

| Fitted undamped coefficient, b = 2.5 | ε = 0.05 | ε = 0.30 | ε = 0.50 |
|---|---:|---:|---:|
| [74/30](data/pathS74.json) | 0.299 | 0.448 | 0.657 |
| [114/30](data/pathS114.json) | 0.303 | 0.437 | 0.609 |
| [54/90](data/pathB90.json) | 0.241 | 0.287 | 0.346 |

At ε = 0.30 the compensated direction retains about 8.19% of the original raw kinetic norm squared on each square and 2.71% on the cube. This descriptive ratio uses the raw feature metric on the full reference bank after fitting. The coefficients for different cores multiply different functions. Dimension and density also vary together here. A universal coefficient or density exponent would require additional controls.

### Separate core, amplitude and spin effects

The direct 2D candidates use [one preconditioned step](optimize.py) from a recentered shape swap. On 74 and 114 a literal 0.05 to 0.30 swap at fixed offset lost 2.68 and 6.49. Comparing **matched refits** gave savings of 0.57 ± 0.24 and 0.34 ± 0.09. Fresh P30 samples gave [0.08 ± 0.07](data/auditP30S74.json) and [0.35 ± 0.08](data/auditrepeatS114.json). The smaller square shows a less convincing core-only effect. At 54/90 the damped 0.45 to 0.50 refit gave only 0.004 ± 0.008. The gain from fitting charge Fourier modes beyond local refitting there was 0.49 ± 0.28.

[Separate ridge fits](refine.py) use 0.012 on previous and charge columns, 0.05 on the new Padé amplitude and 5 on spin columns, relative to their metric diagonals. The spin increment on held-out chains was [−0.22 ± 0.47](data/refineS74.json), [−0.34 ± 0.20](data/refineS114.json) and [0.10 ± 0.10](data/refineB90.json). The interaction, defined as joint saving minus each separate saving with the same parent, was −0.19 ± 0.14, +0.067 ± 0.047 and −0.19 ± 0.06. No consistent superadditivity. Expanding spin cutoff from 4.5 to 5.6 changed the point estimates by less than 0.008. The compact Gaussian spin tilt uses $(1/S_0-1/S_s)/2$ from training structure factors and gave only +0.009, +0.019 and −0.017. On different 3D endpoint samples, the spin block on the damped candidate sometimes helps by about 0.1. Test it again on the optimized undamped state before adding parameters.

The [backflow screen](flowtest.py) sampled every tenth reference save and evaluated the changed local energy and density ratio. The larger positive steps lost energy in all three systems. Smaller steps showed no consistent gain across sizes. These one-sided reweighting estimates near moving nodes are exploratory. See [74](data/flowS74.json), [114](data/flowS114.json) and [54](data/flowB90.json).

### Which leakage matters?

[Finite torus FFTs](data/leakage.json) measure the fraction above 5.5 of $\sum |h_G|^2$. It falls from 23.43% to 3.63% to 0.63% across the three cores on 114. The corresponding 54 numbers are 10.53%, 2.26%, 0.48% undamped and 23.11%, 7.19%, 2.27% damped. For the uniform pair projection, whose coefficients are proportional to $|h_G|^2$, the kinetic norm instead weights $G^2 |h_G|^4$. That high-frequency fraction on 114 drops from 16.98% to 0.80% to 0.034%. None of these is the interacting variational energy. At the origin $Dh(0)=(1+b)^2 I/[\epsilon(1+b\epsilon)^2]$, so 0.05 to 0.30 reduces the slope by a factor of 14.52 for b = 2.5.

## Matched 3D comparison

[Hold the shape fixed](profile_control.py) and compare the fitted path with the same path at 0.58. Each column below averages the paired energy differences on the U58 and profileB90 streams with equal weights and propagates their independent chain errors. The same streams contribute to every row. [Full controls](data/profilecontrol.json) have weight ESS above 97%.

| Change in the 54/90 undamped trial | Saving |
|---|---:|
| ε 0.50 to 0.30, fixed λ = 0.58 | −0.286 ± 0.025 |
| λ 0.58 to 0.287 at ε = 0.30 | +0.484 ± 0.043 |
| λ 0.58 to 0.346 at ε = 0.50 | +0.147 ± 0.027 |
| ε 0.50 to 0.30, optimize both | +0.052 ± 0.010 |
| ε 0.05 to 0.30, optimize both | +0.007 ± 0.007 |
| U58 to profileB90, both changes | **+0.198 ± 0.027** |

The change in preferred core with refitting is large relative to Monte Carlo error. The last row was +0.178 ± 0.043 on the U58 stream used for screening and +0.218 ± 0.032 in the new profile run. This gives a practical reason to profile the coefficient when changing radial shape. The benefits of the milder core relative to 0.05 are primarily numerical on this 3D state.

## A kinetic check that samples the nodes

For a real state let $g=\nabla\log|\Psi|$ and $T_g=K|g|^2$. A simple nodal zero gives $|\Psi|^2\sim x^2$ and $T_g\sim K/x^2$ in the normal coordinate. The mean is integrable but the second moment generally diverges. A small empirical standard error can therefore be misleading for the ordinary kinetic difference. This affects the interpretation of all conventional kinetic flags. A separate [integration-by-parts check with a bounded test vector](stein.py) also reduced the apparent discrepancy on 114.

The [guide sampler](guide.py) targets
$$
\pi_c\propto |\Psi|^2(c+T_g)=c|\Psi|^2+K|\nabla\Psi|^2,\qquad w=1/(c+T_g).
$$
Use $c=500$ in the energy units of the run. The guide uses the gradients already available to the sampler. Its Metropolis ratio includes the guide factor and the forward and reverse drift densities. Reweight each expectation by $w$ and divide by the mean weight. This bounds the weighted $T_g$ and removes the simple-node divergence in its second moment. The proposal drift is damped at high $T_g$. Finite Markov runs and normalized weights still have sampling and ratio error.

| P30S114 | Energy | Direct T minus gradient T | Saves with gradient T > 10,000 | Time split in SE |
|---|---:|---:|---:|---:|
| Ordinary | −31891.56 ± 1.02 | +20.05 ± 6.15 | 0 / 11520 | −0.20 |
| Longer ordinary | −31892.62 ± 0.56 | +17.51 ± 4.86 | 0 / 25344 | +0.31 |
| [Guide 1](data/guideS114.json) | −31893.00 ± 0.72 | +1.60 ± 4.65 | 104 / 26880 | +1.87 |
| [Guide 2](data/guide2S114.json) | −31894.12 ± 0.81 | −4.98 ± 4.20 | 55 / 14336 | **+2.06** |

The weight ESS fraction was 98.2% on both guides. This measures weight concentration, separate from serial correlation. The [tail decomposition](data/nodecheck.json) estimates ordinary probabilities of 0.048% and 0.053% above 10,000. Those events contribute −9.69 ± 1.54 and −9.51 ± 1.63 to the kinetic difference. This explains part of the ordinary-run warning. The two guide estimates of the P30 saving over extended 114, via [reverse IBP 1](data/weightedguideS114.json) and [2](data/weightedguide2S114.json), were 1.66 ± 0.22 and 1.31 ± 0.26. The equal-weight mean is 1.49 ± 0.17. The second time split and absence of independent implementation checks warrant another validation before using the absolute result.

## Reproduction

Use [replay.sh](replay.sh) in a disposable checkout from the parent directory with the banks from the previous study. Pass `--parents` to regenerate those banks. The workflow needs NumPy, SciPy, Python, C++17, OpenMP and several GB for scratch. The native arrays target these balanced cells up to 128 particles and reciprocal indices through 20 for the amplitude. The spin observable uses its own longer grid. Run the steps in order. The saved results were generated in stages. None of these research candidates updates a PR or the leaderboard.
