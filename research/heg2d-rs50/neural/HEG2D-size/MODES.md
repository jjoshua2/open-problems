# Predicting changes in the costs of moving electrons

[Earlier size and filter results](FILTER.md) · [Normalization and observables](METHODS.md) · [Code and replay](#replay)

**The relative response is much easier to predict than the absolute energy.** We made three new small samples, all fully polarized square Gamma cells. They use the same balanced 26-electron source at 30. Two kinds of prediction worked. A projection onto the long-wave modes predicts how far the best amplitude coefficient moves. A collective oscillator predicts how changing eight charge shells redistributes the separate energy costs between motion and amplitude. The oscillator missed our strongest test of the apparent 4/3 law.

All energies are µHa per electron. Positive savings lower energy. Errors are one estimated sampling SE. Forecast tolerances are decision rules on point estimates. They are wider than some sampling errors. Only the predictions in the two locks below were made before their respective fresh draws. Earlier sizes, densities, sources, shape choices and failed attempts informed both models. The input still contains earlier fitted information including the six displacement weights and the empirical spin conversion.

## The test that separated the equations

[Forecast commit](https://github.com/jjoshua2/open-problems/commit/c2413d04f65b70f03d1aca4a9213c858db992c02) · [Protocol](lock12.md) · [Numbers](forecast12.json) · [Paired observations](changes12.json)

At 29 electrons and $r_s=12$, the spectral experiment compares half and full motion with half and full input amplitude. Write $M=E_{00}-E_{10}$, $A=E_{00}-E_{01}$, $G=E_{00}-E_{11}$ and $I=G-M-A$. Here 0 means half, 1 means full. The change $\Delta$ subtracts the older doubled radial compensation from the correctly normalized transfer, keeping the nodes fixed.

| Quantity | Frozen forecast | Measured | Result |
|---|---:|---:|---|
| $\Delta M$ | −89.03 | −86.15 ± 2.09 | Pass within 20% |
| $\Delta A$ | 72.70 | 78.31 ± 1.57 | Pass within 20% |
| $\Delta I$ | 2.16 | 1.79 ± .77 | Pass within 3 |
| $\Delta G$ by addition | −14.16 | −6.04 ± 2.60 | Residual is poorly predicted |
| Normalized I, continuum oscillator | 108.06 | 117.38 ± 2.26 | **Fail** within 5 |
| Normalized I, $150(10/r_s)^{4/3}$ | 117.63 | 117.38 ± 2.26 | Pass within 3 |

The individual changes are large and mostly cancel. Even the passing amplitude forecast was low by 3.6 sampling SE. Absolute normalized $(M,A,G)$ were $(−67.48±7.56,−53.39±6.05,−3.49±9.44)$. The continuum model with the full strain factor gave $(−63.10,−142.77,−74.06)$ and I of 131.82. It cannot price the absolute amplitude cost. The separate long-wave projection from the earlier lock gave a shift of 1.044 versus 1.051 ± .013, an exploratory replication. Both fitted minima were interior, −.373 and .678. Taking the shift as the absolute coefficient lost .27 ± 3.57 against one third. The short plus long interaction forecast also overshot, 13.68 versus 10.82 ± .44. [All arms](projected/test12.json).

## Eight shells are enough for a useful response calculation

[First forecast commit](https://github.com/jjoshua2/open-problems/commit/f6d49af837fa9d51d6c855d4fcd5d8f31692aba4) · [Protocol](lock25.md) · [Numbers](predicted25.json) · [29](projected/test29.json) · [37](projected/test37.json)

Use the [filtered state](FILTER.md) with the core widened by W and a free multiplier $\lambda$ on the long term H. The old choice was 1/3. With $r=r_s$, $p=1+r/20$, $\tau=18.9698943(r/50)^{3/2}$ and $q=r|k|$, define

$$
F_f=\frac1N\sum_{k\in K_+}f_q(|\rho_k|^2-N),\quad
H_q=-\frac{2p\tau}{rq}\operatorname{erfc}(2\sqrt\tau q/r)e^{-q^2/4},
\qquad B_q=N(p^{\rm norm}_q-p^{\rm double}_q).
$$

Here $K_+$ contains one representative per reciprocal pair. The indexed p's are checkpoint coefficients. B is obtained by the midpoint normalization in [predict25.py](predict25.py), using only the source and cell. Define the diagonal approximation

$$
K(f,g)=\frac{10^6}{N}\sum_{K_+}(q/r)^2 S(q)f_qg_q,\quad
S(q)=[S_0(q)^{-2}+8r/q^3]^{-1/2},\qquad
\boxed{\Delta\lambda=-K(B,H)/K(H,H)}.
$$

$S_0$ counts ideal shell overlaps. Both sums use the first eight shells. To derive the ratio, freeze the weights in the kinetic energy and hold the widened core fixed. For an input amplitude change $F_B+\lambda F_H$, the terms depending on $\lambda$ are $\lambda L_H+2\lambda K(B,H)+\lambda^2 K(H,H)$. The unknown force $L_H$ cancels when subtracting minima. The exact fixed-weight K is the averaged product of fractional gradients transformed by the inverse transpose of the map Jacobian, with factor $10^6/(2NL^2)$. Approximate that Jacobian by the identity. Contract gradients of the two density sums. The equal-mode contraction contains $\rho_0=N$ and $\langle|\rho_k|^2\rangle=NS(k)$. Dropping unequal-mode triplets gives the expression above. This last step, truncation and freezing weights are approximations.

The measurements reweight each point in $[-1,1]$ and minimize separately under both normalizations. The empirical minima and their difference are retrospective estimates. The forecast uses no target draws.

| Both at 25 | 29 | 37 |
|---|---:|---:|
| Predicted shift | .695 | .618 |
| Measured shift | .723 ± .013 | .558 ± .008 |
| Doubled optimum | −.029 ± .089 | .108 ± .105 |
| Normalized optimum | .694 ± .093 | .667 ± .104 |
| Predicted saving vs 1/3 from using the shift directly | 3.01 | 1.76 |
| Observed saving vs 1/3 | 2.78 ± 1.67 | 2.43 ± 1.48 |
| Saving vs reciprocal plus quarter correction | 7.52 ± 2.64 | 7.12 ± 2.68 |
| Saving vs transferred starting state | 44.75 ± 8.89 | 38.29 ± 10.74 |
| Final energy | −37710.24 ± 10.71 | −37766.72 ± 11.80 |
| Original I, forecast 44.21 | 45.25 ± .72 | 44.59 ± .91 |

Both shifts passed ±.10. Both gains passed the sign test but individually remain below two SE. All leave-one-chain-out gains were positive. A systematic size error is visible, especially at 37. The shift can only stand in for the absolute optimum if the old optimum is close to zero. On six unchanged-transfer controls the shift is zero by construction. Using zero instead of 1/3 lost 3.60–4.69. Do not deploy this substitution broadly.

### Why the core needs different physics

Compare the saving from a filter on normalized input with its saving on doubled input. For H/3 alone the model gives $-2K(B,H)/3$. Including W by the same diagonal recipe predicted **−9.69 and −3.65**, both wrong in sign. High wave numbers couple to the local pair hole.

[liquid.py](liquid.py) builds a periodic hypernetted-chain (HNC) proxy. With transforms normalized as density times the spatial integral, invert the ideal exchange hole $h_0$ using $V_0=1-1/S_0+\mathcal F[\log(1+h_0)-h_0]$ off the zero mode. Add twice the charge log-pair function including the original softened potential. Approximate the determinant by this exchange input and omit backflow. Solve $c=V+\mathcal F[g-1-\log g]$, $S=1/(1-c)$, $g=1+\mathcal F^{-1}(S-1)$ with $S(0)=0$ and damping .35. The code iterates the indirect correlation to avoid taking the log of a negative trial g.

In spacing coordinates, condition on a pair separated by z. Approximate the force from spectators by the convolution of the bare B force with the hole around the second particle. Adding the bare force screens its Fourier coefficients to $SB$. Weight the remaining W force by the central pair distribution. The estimate is

$$
-\frac{10^6}{2\pi r^2}\int g(z)\nabla W(z)\cdot\nabla B_{\rm screened}(z)\,d^2z .
$$

This neglects conditional triplets. The code uses square symmetry for the two gradient components. Add the separate long estimate, ignoring the nonlinear change when W and H act together.

| Interaction at 25 | Forecast 29 | Measured 29 | Forecast 37 | Measured 37 |
|---|---:|---:|---:|---:|
| H/3 | 10.68 | 10.12 ± .81 | 8.93 | 8.35 ± .56 |
| W | −3.05 | −3.89 ± .31 | −1.88 | −2.40 ± .29 |
| Together | 7.64 | 6.62 ± .57 | 7.05 | 6.18 ± .41 |

The full estimates passed ±1.5 but are high in both cases. Increasing 96 to 192 grid points per axis moved the width prediction by less than .000001 even at 12. Model error dominates discretization here. [Rejected radial holes, convolution, unscreened and product closures](closures.json) · [grid checks](mode_comparison.json).

## From the six velocities to an oscillator

[collective.py](collective.py) · [independent finite difference](oscillator_check.py) · [development results](cost_changes.json)

Use distances in spacing units. The edge field is the gradient of a sum of Gaussians. For the [six inherited speeds](../HEG2D-transfer/state_transfer.py) $s_i$ and widths $a_i=4\pi\beta_i/26$, its scalar kernel is $\sum_i\pi s_i e^{-a_i z^2}/(312a_i)$. Transform in two dimensions and multiply by density $1/\pi$. Linearizing the continuity equation gives

$$
h=q^2\sum_i\frac{\pi s_i}{312a_i^2}e^{-q^2/(4a_i)},\qquad
\rho_{\rm next}\simeq(1+h/8)\rho .
$$

Indeed a longitudinal displacement creates a density change from minus its divergence. The displacement generated by that density is parallel to the original displacement, with multiplier h. This gives the positive sign in the strain factor. Dropping mode mixing also turns the squared field into a sum of $h^2/q^2$ times squared mode magnitudes. Use

$$
P=-\frac{10\tau}{3rq}\operatorname{erfc}(2\sqrt\tau q/r),\quad
Q=-\frac{r^2h^2}{\tau q^2},\quad
A_q=P+Q f(h),\qquad f(h)=1+\frac{-3/4+4h}{1+16h^2}.
$$

The full f comes from the earlier [spectral trial](../HEG2D-response/RESPONSE.md). In the continuum prediction of I we retained only $f(0)=1/4$, the leading term in strain, **chosen after inspecting development results**. Both closures were frozen for the 12 test. The negative argument, no Q, and a centered reference are saved controls.

Take a complex mode with a unit-variance Gaussian reference measure in $\rho/\sqrt N$. A real log-amplitude coefficient U changes the variance to $1/(1-2U)$. Model the normalized input as the oscillator optimum $U=(1-v)/2$ with $v=1/S$. The actual determinant and Jastrow need not satisfy this assumption. The doubled input is modeled by adding $b=-B_q$, the normalized input by $b=0$. Pull back the mode through d steps of the map. With $d=4,8$ and $a=1/2,1$ the resulting coefficient and inverse variance are

$$
l_d=(1+h/8)^{-2d},\quad W=l_d(U+b+aA_q),\quad Z=1-2W .
$$

For a harmonic reference the energy above its ground state is the Dirichlet integral of the log-ratio gradient against the trial density, by integration by parts. With the diagonal mode metric this costs $(W-U)^2/Z=(Z-2v+v^2/Z)/4$ times $10^6(q/r)^2/N$ per half-space mode. Subtract the two inputs before summing. The resulting **single-corner price of the normalization change** in units of that prefactor is

$$
\Delta e_{d,a}=-\frac{l_d B_q}{2}
\left(1-\frac{v^2}{Z_{\rm norm}Z_{\rm double}}\right).
$$

Only changed modes enter, regardless of how many unchanged modes exist. Take the four ordinary contrasts of these prices. At first order the effective motion amplitude is $h(v-1)$ and the imposed amplitude has the opposite sign on important shells. This explains why the two changes can largely cancel. The model neglects transverse motion, higher correlations and changes to the nodal response. It has no target-sampled inputs.

Across nine spin-converted development cells, 29 at 20/25/30/35/40 and 37 at 20/25/30/40, mean absolute errors in $(\Delta M,\Delta A,\Delta I,\Delta G)$ were $(1.61,2.95,.18,1.67)$. Dropping Q raised the amplitude error to 7.99. The 37/40 spectral contrast passed its own checks even though its separate long-wave filter comparison failed. The 42/30 spectral control failed the time split and is excluded. [All alternatives and validity flags](mode_comparison.json).

## A variable density exponent

[Analytic derivative and integration](exponent.py) · [results](exponent.json)

With the continuum baseline $S_0=1$, half-space mode count $Nq\,dq/4$, $j=l_4$, $k=l_8$, $x=v-1-A_q$, $y=v-1-2A_q$, subtraction of the four oscillator corners gives

$$
I_{\rm osc}=\frac{10^6}{16r^2}\int_0^\infty q^3(k-j)A_q F\,dq,\qquad
F=1+\frac{v^2(jkxy-1)}{(1+jx)(1+jy)(1+kx)(1+ky)} .
$$

The constant and single-corner terms have canceled. This removes the large individual costs before quadrature. Write $\langle\cdot\rangle_I$ for an integral weighted by this **signed** integrand divided by its integral. Then

$$
\alpha=-\partial_{\log r}\log I_{\rm osc}
=\frac32-\left\langle\frac{\dot A_q-A_q/2}{A_q}\right\rangle_I
-\left\langle\frac{\dot F}{F}\right\rangle_I .
$$

The dot differentiates by log radius. Both P and Q have an explicit square-root factor. The erfc argument scales as $r^{-1/4}$ and $\dot v=(v^2-1)/(2v)$. The code cancels the denominators inside each integral. It verifies the factored expression against four independent corner evaluations and the derivative against a centered log step of .0001. The finer grid doubles resolution and extends the cutoff from 18 to 28.

| Radius | Width increment | Response increment | Model exponent | Direct local exponent on the transfer path |
|---|---:|---:|---:|---|
| 12 | −.168 | −.157 | 1.175 | 1.292 ± .048 at 29 |
| 25 | −.116 | −.089 | 1.295 | 1.322 ± .049 at 29 and 1.367 ± .056 at 37 |
| 30 | −.102 | −.075 | 1.323 | |
| 40 | −.081 | −.053 | 1.366 | |

**This produces a crossover through 4/3, not a derivation of an exact 4/3 law for electrons.** The high-density failure remains. Replacing the continuum by the discrete 29 shell sum at 12 only changed 108.06 to 108.09. Restoring the ideal exchange structure factor gave 110.46. These checks were made after the test.

The direct slopes differentiate the normalized estimators with both explicit energy terms and the weight covariance. The finite-difference cross-check uses the actual reference radius in the conversion from the inherited 15-unit helper. Initially reusing the hard-coded 30 conversion at 25 failed this check. [corner_change.py](corner_change.py) generalizes the units and gives maximum errors below .000007 on the 32-row checks. At 25, holding the fractional state fixed gave 1.160 and 1.218. Most of the missing exponent came from the square-root Jastrow response. The special density carrier changed the slopes of M and A by +1.63 and −1.76 at 29, +1.56 and −1.74 at 37, yet moved the exponent by less than .001. This cancellation is a useful constraint on future density models.

## Predicting a cusp error before probing the contact

[Directional calculation](contact25.py) · [all 48 probes](contact25.json) · [earlier patch](../HEG2D-tangent/THEORY.md)

The quarter correction puts the radial slope in physical coordinates. A determinant term survives it. Let a physical separation be $R e$, let G be the relative derivative of the eight-step forward map at contact, and put $a=G^{-1}e$. The input separation is $Ra+O(R^3)$ by exchange symmetry for a smooth map. At the two identical rows of the backflow determinant, remove one row and find a unit right null vector of the remaining orbital matrix. Contract the orbital gradients at the common point with that vector to obtain w. This gives the linear variation in the missing row up to a constant. The separation of the two backflow points is

$$
R C a+2\eta_\parallel'(0) R^2 |a|a+O(R^3),\qquad
C=(1+2\eta_\parallel(0))I_2+\sum_{j>2}\nabla[\eta(R_j)d_j].
$$

Here $d_j$ runs from each spectator to the common point, and $R_j=|d_j|$. Smooth spectator changes even in R do not enter at first order. Factor the leading antisymmetric zero out of the determinant. When $w\cdot Ca\ne0$ the **excess physical log slope over 1/3** is

$$
2\eta_\parallel'(0)|a|\frac{w\cdot a}{w\cdot Ca}.
$$

Near nodal directions the denominator can be small. The smallest observed absolute alignment cosine was .027. No directions were removed. The widened potential and Fourier filter are smooth at contact. We computed the formula at coincidence using six backgrounds and four directions per size, then evaluated the full JAX state on both sides at .0005, .001, .002 and .004 bohr and extrapolated successive secants of $\log|\Psi|-\log R$.

| At 25 | Median original absolute bias | Maximum prediction error | Median bias after patch | Worst after patch |
|---|---:|---:|---:|---:|
| 29 | .03252 | .0000131 | .00000018 | .0000137 |
| 37 | .03266 | .0000061 | .00000031 | .0000074 |

Use the earlier compact backflow patch with support $.08r_s$ and the transferred radial cutoff. It cancels the displayed derivative. The short support is a design choice. This changes nodes. All energies above use the **unpatched** determinant. No energy gain is inferred from slope accuracy. For the radial quarter term alone on the reciprocal state the fresh energy gains were 2.53 ± .66 at 29/12 and .89 ± .14 and 1.13 ± .18 at 29/25 and 37/25.

## Replay

From this directory in the full branch, use the [existing environment](FILTER.md#use-and-reproduce). The tested environment used Python 3.12, NumPy 2.3.5, SciPy 1.17.0, Numba 0.68.1, JAX 0.6.2 with x64 and g++. Run the following in a fresh checkout.

~~~bash
bash replay_modes.sh
source env.sh
python - <<'PY'
import state25
instance, params = state25.generate(29)
apply = state25.build(instance)
contact_variant = state25.build(instance, repair=True)
PY
~~~

The script checks the inherited manifests and new locks, compiles the source helpers and recomputes the tables from the archived arrays. Separate JAX and compression runs are stored as checked diagnostics. To regenerate them and the energy polynomials, use **a disposable checkout** and run bash regenerate_modes.sh. Add --sample to repeat the three draws as well. This overwrites numerical files and may change binary hashes. The working entry points are the scripts above. Standalone prototype sweeps in metric.py and shell_law.py predate registration of test cells.

Each new ensemble used 24 independent chains, half uniform and half compressed to .14, 4800 warmup steps, stride 64 and 80 retained rows. No restarts or pooling of failed arms. Minimum chain acceptance exceeded .39. Weight ESS fraction must be at least .15 and peak chain mass at most .25. Require split rank and folded R-hat at most 1.05, time and start split differences at most 3 combined SE and negative volume-adjusted compression probes. These finite screens cannot prove global stability. The test12, test29 and test37 results retain all forecasts, overlap, paired differences, splits and chain deletion ranges. Paired SE uses the larger of blocking and chain jackknife. Reoptimized minima use delete-chain jackknife. A regret against a selected optimum is descriptive. The time split at 37/40 rejected the long-wave optimum and gain. At 42/30 it rejected two spectral arms. Separate unflagged contrasts remain archived.

The original 25 lock contained a faulty branch in the verification routine for fresh samples. [Frozen file](original25/mode_bank.py) retains its original hash in mode.sha256. The [working verifier](mode_bank.py) compares four points of the coefficient family on 16 rows against the direct transform. Sampling, forecasting and estimation were unchanged. The five-feature bank includes two unused higher moments. Zero-shift controls are identities, not independent confirmations.

### Physical precedents

The motivation for the mode reduction is [Bohm and Pines on collective fields](https://doi.org/10.1103/PhysRev.92.609), [Holzmann et al. on backflow and three-body correlations](https://arxiv.org/abs/cond-mat/0304165) and the [2D RPA reference](METHODS.md). For pair and triplet approximations see [Ceperley on many-body trial functions](https://people.physics.illinois.edu/Ceperley/papers/175.pdf), [the HNC literature](https://doi.org/10.1088/0953-8984/21/4/045502) and [triplet convolution approximations](https://doi.org/10.1093/pnasnexus/pgad184). The specific projection, oscillator pricing and directional test here are working hypotheses applied to the existing trial family. No priority claim is made.
