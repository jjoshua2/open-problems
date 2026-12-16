# A scalar charge response for eight shells

[Spin and density study](SPIN.md) · [Prediction API](charge_response.py) · [Frozen test](spin14_lock.md) · [Numerical results](spin26/rank.json)

We seek the **change** in the motion, amplitude and mixed energy contrasts when the input charge correlations change at fixed nodes. This question admits a useful simplification even though the three absolute costs remain difficult to predict. All energies are in µHa per electron.

## Diagonal mode calculation

Use the four spectral trials from [MODES.md](MODES.md). The motion depth is $8d$ and the log amplitude multiplier is $a$, where $d=(1+i)/2$ and $a=(1+j)/2$. With $i,j$ either zero or one, define

$$
M=E_{00}-E_{10},\quad A=E_{00}-E_{01},\quad
I=E_{10}+E_{01}-E_{11}-E_{00},\quad G=M+A+I.
$$

Add to the input log wavefunction the term

$$
N^{-1}\sum_{k\in K_+} b_q (|\rho_k|^2-N),\qquad b_q=N\Delta p_q.
$$

Here $\rho_k$ is the unnormalized Fourier density, $K_+$ contains one representative of each opposite pair and $p$ is in checkpoint units. The dimensionless wave numbers $q=|k|r$ with $r=r_s$ are $\sqrt{4\pi n/N}$ for $n=1,2,4,5,8,9,10,13$. Let $m_q$ count representatives per shell. Use the ideal finite occupation overlap structure factor $S_0$ including the given spin populations. Define

$$
w=10^6 m_q(q/r)^2/N,\qquad v=1/S=\sqrt{S_0^{-2}+8r/q^3}.
$$

Use the same six motion scales and amplitudes as [collective.py](collective.py). With its coefficients $s_i$, Gaussian widths $a_i$ and $\tau=\tau_{50}(r/50)^{3/2}$,

$$
h=q^2\sum_i\frac{\pi s_i}{312a_i^2}e^{-q^2/(4a_i)},\qquad
P=-\frac{10\tau}{3rq}\operatorname{erfc}(2\sqrt{\tau}q/r),\qquad Q=-\frac{r^2 h^2}{\tau q^2},
$$

$$
F=P+Q\left(1+\frac{-3/4+4h}{1+16h^2}\right).
$$

The amplitude field $F$ is called A in the implementation. Under the independent Gaussian approximation to the charge modes, inverse transport of the quadratic log amplitude gives

$$
\ell_d=(1+h/8)^{-16d},\qquad Z=1+\ell_d(v-1-2aF-2b).
$$

For $Z>0$ the excess is $w(Z-v)^2/(4Z)$. Its derivative with respect to $b$ is exactly

$$
D(d,a)=\frac{w\ell_d}{2}\left[(v/Z)^2-1\right].
$$

Taking the four differences gives the full oscillator prediction. In particular at $b=0$, write

$$
j_*=(1+h/8)^{-8},\quad
L(t)=\frac{t}{2}\left[\left(\frac{v}{1+t(v-1-F)}\right)^2-1\right],\qquad
\chi_q=w[L(j_*)-L(j_*^2)].
$$

This is the motion row. Our **reduced hypothesis** for a small charge change is

$$
\delta(M,A,I)\simeq (1,-1,0)\sum_q\chi_q b_q.
$$

Why expect this direction? Treat $h,F$ as order $\epsilon$ at fixed $S$. Expansion at $b=0$ gives

$$
\partial_b M=-wh(1-S)+O(\epsilon^2),\qquad
\partial_b A=-wFS+O(\epsilon^2),\qquad
\partial_b I=-whFS(1-3S)+O(\epsilon^3).
$$

The mixed difference removes every term depending on just one trial axis. Its response starts an order later. Where $F\approx-h(v-1)$ the first two derivatives also nearly cancel. This matching of two spectral shapes is contingent. The reduced rule was selected on six cells at 22. It uses the unexpanded motion row, with no regression of its eight entries. It discards the full model's residual response in the sum and cannot price that residual reliably.

Two useful consequences follow.

* For a requested small change $D_M$, minimizing the diagonal kinetic budget $\sum_q K_q b_q^2$ with $K_q=w_q S_q$ under $\chi^T b=D_M$ gives $b^*=D_M K^{-1}\chi/(\chi^TK^{-1}\chi)$ by a single multiplier. The API returns $b^*/N$. This is a constrained direction in a proxy metric, with no guarantee of a lower total energy.
* For a centered shift from $b=B/2$ to $-B/2$, subtraction before differencing the corners gives exactly $w\ell_d B[1-v^2/(Z(0)^2-\ell_d^2 B^2)]/2$ per corner in the oscillator. Even powers cancel. [spin_response.py](spin_response.py) checks the subtraction and the differential numerically. This centered expression priced the last two finite imposed changes in [SPIN.md](SPIN.md). The earlier two used the oscillator change from $B$ to zero.

## Measuring the response independently

Differentiate the normalized variational estimate at each corner. Let $\phi$ be the eight input log derivatives, $u=\nabla\log|\Psi_0|$, $J$ the Jacobian of the motion map and $g_a=u+a\nabla\mathcal A$ for spectral log amplitude $\mathcal A$. In fractional coordinates at box side $L_{\rm box}$ set $s=10^6/(2NL_{\rm box}^2)$. With normalized corner weights $\pi$ and the existing integration-by-parts integrand $e$, each column is

$$
2s\left\langle(J^{-T}g_a)\cdot(J^{-T}\nabla\phi)-u\cdot\nabla\phi\right\rangle_\pi
+2\operatorname{Cov}_\pi(e,\phi).
$$

The covariance differentiates the normalized weights. [spin_modes.py](spin_modes.py) propagates the gradients through the eight steps and [spin_rank.py](spin_rank.py) takes energy differences to form the measured $3\times 8$ matrix $Y$. A centered finite difference of the linearized integrand with full exponential reweighting checks this assembly to within $1.2\times10^{-7}$ across the twelve cells. It shares the local derivatives. The finite experiments below include the quadratic term as well.

The first column of scores is the share $\sigma_1^2/\|Y\|_F^2$ captured by the best single singular direction **estimated on those data**. The next two give $\|\widehat Y-Y\|_F/\|Y\|_F$ for two analytic predictions. In the split check we learn only a left singular vector from half the chains, balanced by start, and measure its captured fraction on the other half. The two directions of that check captured at least 98.68% across the cells, up to rounding. They use the same shell basis.

| Populations | Radius | First share (%) | Reduced error (%) | Full error (%) |
|---|---:|---:|---:|---:|
| 13+13 | 22 | 99.74 | 11.43 | 16.0 |
| 21+5 | 22 | 99.72 | 12.43 | 19.2 |
| 25+1 | 22 | 99.91 | 9.52 | 16.9 |
| 25+25 | 22 | 99.85 | 6.54 | 8.9 |
| 45+0 | 22 | 99.86 | 9.36 | 14.0 |
| 45+5 | 22 | 99.92 | 8.76 | 17.6 |
| 29+0 | 8 | 99.74 | 18.03 | 13.1 |
| 37+0 | 10 | 99.66 | 13.69 | 12.5 |
| 29+0 | 12 | 99.91 | 9.91 | 10.0 |
| 29+0 | 25 | 99.96 | 5.91 | 9.8 |
| 37+0 | 25 | 99.85 | 6.95 | 13.3 |
| 25+1, fresh | 14 | 99.93 | 13.71 | 16.2 |

The last row was forecast before sampling. Its delete-chain SEs are .09 and 2.26 percentage points for the first share and reduced error. It passed the declared thresholds of over 98% and under 20%, respectively. The five preceding rows used archived samples with some directions already known. At 8 and 10 the full oscillator beats the reduction. [Rescaling the columns](spin26/metric.json) by $1/\sqrt K$ or $1/S$ gives minimum shares about 99.4% and 99.68% and maximum reduced errors about 13.36% and 14.32%, respectively. The norm and the family of input perturbations matter.

## A deliberate search for failure

[Code](spin_null.py) · [Arm and paired diagnostics](spin26/finite.json)

On four existing ensembles choose $a_q=-\chi_q/K_q$ and a second direction $a_q(q^2-\langle q^2\rangle_{Ka^2})$. The second has zero predicted linear response by construction. Scale each to $\sum K b^2=9$ and compare $+b$ minus $-b$. These are retrospective tests with full reweighting, compression checks and the quadratic kinetic change. All eight comparisons passed the screens. Minimum arm ESS fraction was .220.

| Populations, radius | Predicted along M | Measured along M | Measured perpendicular M, predicted zero |
|---|---:|---:|---:|
| 13+13, 22 | −59.63 | −59.61 ± 1.07 | 2.37 ± 1.21 |
| 25+1, 22 | −60.41 | −62.02 ± 1.12 | 2.13 ± 1.11 |
| 45+5, 22 | −48.91 | −52.13 ± 1.64 | .16 ± 1.23 |
| 25+1, 14 | −81.68 | −82.16 ± 1.75 | 5.54 ± 1.66 |

The radius-14 perpendicular result exposes a measurable residual. Even the large parallel response there has $\Delta A=74.41\pm1.55$ and $\Delta I=2.05\pm.66$, leaving $\Delta G=-5.70\pm2.38$. Small errors relative to the individual rows can dominate the sum. A next test would use a second direction for that residual and freeze its sign at a fresh density before computing it. Neither the oscillator nor this reduction enforces the short-range cusp or justifies extrapolation to arbitrary size.
