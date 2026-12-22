# A longer-range amplitude and an angular spin-response test

[Direct runs and optimizer tables](results.md) · [Square wavefunctions](pade.py) · [All coefficients](data/) · [Replay](replay.sh) · [Previous round](../joint/README.md)

All energies and positive savings are in µHa per electron. The results are internal VMC estimates. Parent states, selection and repeated testing matter at this precision. The square tests keep every orbital parameter frozen. Grok can independently verify the two extended square candidates before considering a submission.

## Which state to try

Run from `research/heg-periodic-fields` with `PYTHONPATH=spectra:joint:response:exchange`. Use float64, positions in Cartesian bohr and the first half of particles spin-up.

```python
from pade import make_extended, make_square

trial = make_extended(n=114)     # or 74, rs = 30
transferred = make_square(114)  # shared 74-derived P25
sign, logabs = trial(X)
```

The reference backend is NumPy. The functions accept an array backend through `xp`. Independent JAX and leaderboard validation remain outstanding. Keep [joint/evaluator.py](../joint/evaluator.py), [joint/weights.json](../joint/weights.json), [weights.json](weights.json) and the per-size [74](data/modelsS74.json) and [114](data/modelsS114.json) coefficient files. Both factories start with g, which already contains the previous Gaussian residual. Use **one** new multiplier. Adding both would duplicate the Gaussian and Padé compensation.

| 2D square at 30 | Previous g | P25 from 74 | Extended with separate Fourier fits | Extended saving over g |
|---|---:|---:|---:|---:|
| 74 | −31892.09 ± 1.25 | −31902.19 ± 1.82 | **−31904.19 ± 1.64** | **10.18 ± 0.39** |
| 114 | −31874.91 ± 1.51 | −31882.32 ± 0.71 | **−31891.73 ± 1.45** | **16.89 ± 1.01** |

Absolute columns are direct independent samples. Differences in the last column average forward and reverse integration-by-parts estimates. Both extended direct runs passed start, time and kinetic checks at the two-SE threshold. The original P25 run on 114 had a −3.40 SE uniform-versus-compressed difference. The displayed longer repeat used 24 chains, burn 5600, 832 saves and stride seven, passing all three. P25 uses identical coefficients and offset per particle on 74 and 114. It saved 8.46 ± 0.44 and 7.73 ± 0.22 over g, respectively. On that longer repeat the extended factor saved another [9.53 ± 0.64](data/versusP25S114repeat.json) over P25. The first 114 bank gave 9.56 ± 0.82, and 74 gave 2.20 ± 0.42. These comparisons share some samples. Use the direct comparison to g for total savings.

### Distinct triples, projections and the Fourier control

For scaled pair displacement $x$, take $k=2\pi/L$, $v_a=1-\cos(k x_a)$ and $t=\sum_a(v_a+v_a^2/6+2v_a^3/45)/k^2$. With $s=\nabla t$ and $r=\sqrt{2t+\epsilon^2}$, use

$$
h=s\frac{(1+b)^2}{r(1+br)^2}\,D(t),\qquad
Z(h)=\sum_i\left(\left|\sum_{j\ne i} h_{ij}\right|^2-\sum_{j\ne i}|h_{ij}|^2\right).
$$

P25 uses $b=2.5$, $\epsilon=0.05$, $D=1$. This smooth field is inspired by the kinetic cross term of a pair log amplitude. It leaves the cusp to the parent. The softening and the torus mapping make it a variational basis function. It does not equal the exact parent force. The sign and scale follow from the energy covariance. [scan.py](scan.py) tests the alternatives including the 30% and 50% steps. The undamped variant gave larger savings in the square cells than a short-range envelope. At 74, shrinking the new P25 step to half lowered the saving from 9.17 to 6.27 in the same forward comparison. Changing $b$ to 1.5 gave 9.67 ± 0.87, too little separation to select a universal optimum.

Write $P$ for the previous 31 raw columns. For features $F$ define $G=K\langle\nabla F\cdot\nabla F^T\rangle$, $b_F=\operatorname{cov}(F,E_L)$ and $K=5\cdot10^5/(Nr_s^2)$. The regularized quadratic step in a feature subspace $U$ is

$$
d_U=-U[U^T G U+0.012\,\mathrm{diag}(U^T G U)]^{-1}U^T b_F.
$$

Train on eight original g chains. Use the change $d_{[P,Z]}-d_P$ in a single $\operatorname{asinh}$ of centered raw columns. For the extended trial, add the Fourier columns to the larger solve, keeping the same subtraction. The other eight chains score the result. The Fourier test uses every second save on both halves. A finite ridge leaves some residual projection onto old columns. For a smooth positive factor $e^u$, integration by parts gives the exact identity

$$
E_{new}=\frac{\langle e^{2u}(E_L+K|\nabla u|^2)\rangle}{\langle e^{2u}\rangle}.
$$

Reverse the sign of $u$ on new endpoint samples to recover the parent. The identity holds for exact expectations. Empirical ratios have sampling error and finite-sample bias. A separate [two-endpoint bridge](paired.py) recomputes both local energies with bounded mixture weights. ESS in [results](results.md) measures weight concentration only. The global asinh is a finite-cell safeguard and does not factorize for disconnected subsystems.

The nonzero low-wavevector pair content of a distinct three-electron sum is easy to see. In an independent uniform reference, average the center of an ordered triple over the torus at fixed neighbors $j,k$. With $h_G=\int h(x)e^{-iGx}dx$, volume $\Omega$ and $\rho_G=\sum_j e^{iGx_j}$, the resulting pair projection summed over triples is

$$
\mathcal P_2 Z=\frac{N-2}{\Omega^2}\sum_{G\ne0}|h_G|^2(|\rho_G|^2-N).
$$

An odd periodic field has zero mean, so conditioning on the center and one neighbor gives zero. This derives the displayed projection under the uniform reference. The interacting kinetic metric changes the optimal projection. Removing repeated neighbors alone cannot remove that pair dependence. Small existing Fourier coefficients likewise give no bound on the gain from refitting them.

[pairtest.py](pairtest.py) uses one sign of each $G$ and sums $|\rho_G|^2/N-1$ by shell. The first 16 shells have individual columns, with the rest binned at width 0.24 up to $|G|=4.5$. Low means the original first eight shells through integer squared norm 13. High means every later shell. The table shows held-out savings over g on matched subsamples.

| Cell | Padé only | Low pairs | High pairs | All pairs | All with Padé | Increment over all pairs |
|---|---:|---:|---:|---:|---:|---:|
| [74](data/pairS74.json) | 8.74 ± 0.83 | 6.48 ± 0.32 | 4.78 ± 0.79 | 7.32 ± 0.51 | 10.42 ± 0.44 | 3.10 ± 0.52 |
| [114](data/pairS114.json) | 8.04 ± 0.69 | 10.99 ± 1.60 | 11.74 ± 1.36 | 13.00 ± 1.97 | 15.86 ± 1.92 | 2.86 ± 0.34 |

The extension retains within-cell permutation symmetry, inversion and translation. The trace of each centered density mode is $-2|G|^2$ times the mode, which enables the direct sampler in [extended.py](extended.py). [Portable comparisons](data/portable.json) and [Fourier comparisons](data/portableExt.json) cover the NumPy values. The [P25 update](cachecheck.py) tracks both fields and the raw polynomial counterterms in linear work per proposed electron, with 120 mixed accepted and rejected moves in each geometry. An extended implementation can additionally update each complex density by adding its new phase and subtracting its old phase, in $O(\#G)$ per proposal. Only the P25 and Dsoft incremental implementations were tested here.

The [74 bridge](data/bridgeS74.json) gave 11.46 ± 0.63 and the [114 bridge](data/bridgeS114.json) gave 16.85 ± 1.18, using the same re-evaluated configurations as the extended IBP comparison. The discrepancy at 74 is worth a fresh repeat. These estimators are correlated. In the underlying screen the raw unprojected Padé multiplier with coefficient 0.55 **cost** 48.69 ± 2.31 at 74, 36.31 ± 2.32 at 114 and 33.92 ± 0.90 in 3D. Its ESS fractions were only 35%, 29% and 15%. Avoid applying that raw coefficient to these parents.

## What transfers to 3D

At cubic 54/90 we explicitly sampled the Gaussian model plus the [existing compact backflow](../joint/flow.py) at −0.50. Two direct energies were −8462.72 ± 0.57 and −8463.03 ± 0.36. Signed bridges against separate Gaussian samples gave [1.331 ± 0.176](data/comboGain0.json) and [1.287 ± 0.148](data/comboGain1.json). In those files, vsAlt denotes the saving over the Gaussian parent. The two comparisons share the selected architecture. The first comparison reuses an earlier screening bank.

Dsoft uses $b=2.5$, $\epsilon=0.45$, $D=\exp(-2t/1.5^2)$. Fit on the first eight combo0 chains and score on combo1. The forward saving was 0.253 ± 0.021. The first Dsoft direct run flagged a 3.00 SE kinetic difference. Its repeat passed all three checks but returned a reverse saving of 0.344 ± 0.029, about 2.5 combined SE from the forward estimate. A small favorable effect is plausible. Use the Gaussian plus backflow as the 3D priority. The [repeat parameters](data/DsoftB90repeat.json) include the full native state in the order used by [validate.py](validate.py).

### Density transport

For the earlier Gaussian, use $\lambda=0.138\sqrt{r_s}$ as an initialization. Estimate $w=(G_{PP}+0.012\,\mathrm{diag}G_{PP})^{-1}G_{PZ}$ and the center from target geometries alone. The net direction is $\lambda(-w,1)$. This needs no local-energy targets. The [transfer tests](results.md#width-one-gaussian-transfer) show that this procedure tracked a scalar energy refit on the eight parents tested. A nearly flat energy minimum can conceal differences in coefficients. The 75 and 100 fitted scalars were 1.55 and 1.35. These data do not identify a density exponent.

Keeping ten pair coefficients fixed and scaling all remaining coefficients by the square root did not consistently improve over uniform scaling. On 114 the cross-dimensional split gave 0.15 ± 0.03 with the old center and 0.98 ± 0.48 with a new center, versus 1.73 ± 0.20 using target geometry. The center affects the local slope of the outer asinh. For a fair comparison all columns in the table recenter. See [transport.py](transport.py) for the fixed-offset controls. The 75 and 100 parents are archived frozen-follow q states, 34 uses the local triangular state, and 114/40 combines its archived bare coefficients with scaled 30 corrections. The latter four tests use only eight chains, split four and four. The 75 kinetic and 114/40 start flags make those rows preliminary.

## A cubic angular response and its failure at high wavevector

For a finite unpolarized sea with the same occupied set $K$ for both spins, the exact free spin structure factor is
$S_0(G)=1-|K\cap(K+G)|/|K|$. For the interacting state use $S_s(G)=\langle|\sum_j s_j e^{iGx_j}|^2\rangle/N$.
The [previous angular observable](../joint/README.md) uses radius $R=3.6$, a factor $e^{i\pi/3}$ and a sum over unordered bonds. With one representative of each reciprocal pair,

$$
Q_2^s=-\frac{2\pi}{\Omega}\sum_{G>0} W(G)e^{2i(\phi_G+\pi/6)}[S_s(G)-1],\quad
W(G)=\frac{48R^4 J_6(RG)}{1.8^2(0.75)^3 (RG)^4}.
$$

The peak is at $G r_s=1.37805$ with height 1.23691 in scaled units. Quadrature agreed to $9\times10^{-16}$. The subtracted self term and counting both signs consistently matter. The [spectral code](spin.py) checks the exact occupied-set sum and compares the truncation at 9 against direct bonds. The maximum allowed absolute component discrepancy is $2\times10^{-5}$.

A useful starting approximation is the collective structure-factor relation in [Eq. 2.13 of arXiv:1912.05685](https://arxiv.org/pdf/1912.05685#page=7). Apply its form as a hypothesis to the spin channel. Write $S_s^{-2}=S_0^{-2}+U_s$. Differentiating gives

$$
\delta S_s=(S_s/S_0)^3\delta S_0-\tfrac12 S_s^3\delta U_s.
$$

Neglecting the second term predicts a cube of the **radial** enhancement for small angular changes of occupation. This is a conditional derivative. Finite twist changes, angular mode coupling and twist-dependent interactions can all violate the approximation. We approximate the derivative within each band by the cube of its ratio of sums, then weight the exact free angular contribution of each band. There is no fitted multiplier. The exponent was motivated after seeing the first 120-electron ratios, and earlier real-space totals were already known. This is a consistency test. [law64.py](law64.py) evaluates the prediction on 64 with the radial ratios measured on those same chains.

| TRI64 density | Cubic prediction | Measured imaginary spin amplification |
|---|---:|---:|
| 30 | 3.629 ± 0.038 | 3.558 ± 0.167 |
| 31 | 3.669 ± 0.023 | 3.636 ± 0.227 |
| 32 | 3.654 ± 0.029 | 3.794 ± 0.206 |
| 33 | 3.553 ± 0.030 | 3.696 ± 0.253 |

The original 120 cell has rows $(10,0),(-10,12)$ in the primitive basis. The [second 32 run](data/power146100000.json) uses first-run radial inputs. The 10 and 20 runs hold the backflow fixed, scale the 32 amplitude coefficients and centers by $\sqrt{r_s/32}$, and use the target cusp. They are probes of the same trial family, without energy optimization. Prediction errors from the approximation are additional to Monte Carlo errors.

| Density and twist difference | Linear radial prediction | Cubic | Measured imaginary difference |
|---|---:|---:|---:|
| 10, 11−10 | −0.01554 | −0.02700 | −0.03113 ± 0.00412 |
| 20, 11−10 | −0.01715 | −0.03631 | −0.03359 ± 0.00714 |
| 32 first, 11−10 | −0.01811 | −0.04302 | −0.04316 ± 0.00587 |
| 32 repeat, 11−10 | −0.01811 | −0.04302 | −0.03246 ± 0.00486 |
| 32 first, 01−10 | +0.00904 | +0.02106 | +0.02831 ± 0.00665 |
| 32 repeat, 01−10 | +0.00904 | +0.02106 | +0.03001 ± 0.00629 |

A sharper test is where the free twist contrast vanishes **exactly**. Every mode at $G r_s\ge3$ in these cells has $S_0=1$. In 11−01 the interacting imaginary contribution between 3 and 9 was **−0.001295 ± 0.000197** and **−0.000959 ± 0.000199** on independent streams. See [time and start splits](data/splits.json) and [full bands](data/highQ.json). The effect is only about 1.5–1.8% of the total contrast. It is concentrated at 3–3.6. The 3.6–4.2 interval containing the triangular reciprocal peak gave −0.000002 ± 0.000037 and −0.000012 ± 0.000051. These are exploratory bins. The 11−01 comparison combines two contrasts chosen after examining the first run. The tail passes the start and time checks in both runs. Bragg start checks failed on the 11 states at 10 and 32. This residual rules out a purely wavevector-local multiplication of the free twist contrast for these trial states. It can arise from ordinary correlation-induced redistribution. There is no inference of spontaneous nematic order.

## Intermediate-phase test at 30–33

[tri.py](tri.py) replaces the two Cartesian axes by the three shortest triangular reciprocal directions $u_a$. With $k$ the shortest reciprocal length use
$t=\frac{2}{3k^2}\sum_a f(1-\cos(k u_a\cdot x))$, $f(v)=v+v^2/6+2v^3/45$.
The identity $\sum_a u_a u_a^T=3I/2$ preserves the short-distance normalization and sixfold cell symmetry. The off-diagonal Hessian enters the kinetic derivative. Numerical checks include reflection and period shifts.

We fit one Gaussian plus Padé change relative to the first 30 features on eight F32 chains and freeze every coefficient and the center. Use the other eight at 32 and all 16 elsewhere. For the reflected orbital states A and B we use the symmetric mixture and evaluate their signed sums and differences. For either parity $\Phi=A\pm B$, the positive multiplier $e^u$ gives the numerator $e^{2u}[\Phi H\Phi+K\Phi^2|\nabla u|^2]$ in the energy integral. This avoids dividing by the moving cancellation surface.

| Density | Fluid saving | Same frozen change, pinned crystal | Corrected odd minus even |
|---|---:|---:|---:|
| [30](data/triF30.json) | 5.78 ± 0.36 | 2.99 ± 0.32 | +1.76 ± 1.21 |
| [31](data/triF31.json) | 6.69 ± 0.33 | 3.36 ± 0.27 | +0.25 ± 1.02 |
| [32](data/triF32.json) | 6.84 ± 0.33 | 3.40 ± 0.24 | −1.48 ± 1.63 |
| [33](data/triF33.json) | 6.17 ± 0.27 | 2.53 ± 0.33 | +0.28 ± 1.01 |

These are importance-sampled amplitude changes on existing banks. Crystal-specific refits recovered 3.46–4.99. The frozen fluid change favors the family on which it was trained. Neither the pinned control nor a small two-determinant parity gap locates a melting transition. A credible next phase comparison needs matched momentum-projected crystal optimization, low-bias twists, and connected long-distance order as size grows.

## What happened to selective shrinkage

[canonical.py](canonical.py) reconstructs all 24 original one-step comparisons at the original inputs. It verifies the unshrunk update against the stored parameters. There is no rolling retraining comparison here. For stabilized blocks $M=L L^T$, $G=H H^T$, decompose $L^{-1} C H^{-T}=U\,\mathrm{diag}(s)V^T$. In these coordinates $P=U^TL^{-1}b_n$, $Q=V^TH^{-1}b_a$. The normalized sum and difference gradients are $\delta_\pm=(P\pm Q)/\sqrt2$ and the quadratic solutions are $-\delta_\pm/(1\pm s)$. A scalar shrinkage $\gamma$ for an unbiased noisy gradient of variance $v$ and true mean $\mu$ minimizes expected quadratic error at $\mu^2/(\mu^2+v)$. Substituting $(\delta^2-v)_+$ for $\mu^2$ yields the proposed positive-part rule. It is an estimate. In particular the curvature is estimated on the same training data.

Variance uses the covariance of chain-level gradients with fixed estimated axes. Pooling the uncoupled amplitude complement avoids dependence on an arbitrary basis. Shrinkage won 14 of 24 point comparisons with median change +0.033. It helped the first 114 update by 2.64 and hurt the third by 1.21. See the [individual results](results.md#spectral-shrinkage-on-each-stored-update).

On the worst [30 fluid step](data/svdF302.json), shrinkage multiplied the leading difference mode by 0.113. The subsequent trust factor grew from 0.00602 to 0.05351, giving a **net multiplier of 1.0025**. The loss barely changed. [Using the smaller of the two caps](caps.py) reduced the loss from 2.88 ± 1.38 to 0.15 ± 0.17, and from 1.73 ± 0.60 to 0.03 ± 0.27 on the last 32 fluid step. This retrospective modification also lost about 1.16 and 1.17 relative to ordinary shrinkage on the first fluid steps. Keep alternating as the default. A useful follow-up would constrain individual unresolved modes directly while leaving well-resolved early steps free.

## Reproduction

Run [replay.sh](replay.sh) in a disposable checkout. It rebuilds the shared samplers and regenerates the archived trajectories from seeds and parameters. Requires Python, NumPy, SciPy, a C++17 compiler and OpenMP. [report.py](report.py) regenerates the numerical appendix from the small JSON records alone. Calculations ran in stages. A full clean serial replay remains unchecked. No PR or leaderboard changes were made.
