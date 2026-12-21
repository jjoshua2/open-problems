# A cusp-preserving spin correction and a test of the intermediate phase

**Main result.** A single spin polynomial lowers the energy of the transferred 2D Slater–Jastrow–backflow (SJB) parents. On 114 electrons at $r_s=40$ the change lowers the direct energy by **13.76 ± 1.91 µHa/e** and reverses the sign of the proposed spin-band contrast. The determinants and their nodes are unchanged. The sign of the energy gradient also changes between parents, so a one-number refit on the actual target is important.

[Portable correction and refit](spin_patch.py) · [Fresh 74/30](data/validate74_30.json) · [Fresh 114/30](data/validate114_30.json) · [Fresh 90/34](data/validate90_34.json) · [Fresh 114/40](data/validate114_40.json) · [Archive checks](check.py) · [Previous derivation of the shell ratio](../shells/README.md)

## Repeating the energy test from both directions

Gains are old energy minus new energy in µHa per electron. Errors are one sampling SE, using chains as independent units. Forward samples the original state and reweights to the correction. Reverse uses independent walks sampled directly on the corrected state and reweights back. Direct subtracts the two unweighted means. All three estimates use the same two ensembles. Avoid treating them as three independent experiments.

| Square | Frozen $t$ | Forward | Reverse | Direct | Weight ESS fractions, forward / reverse |
|---|---:|---:|---:|---:|---:|
| 74/30 | −1.5 | 4.91 ± .57 | 4.79 ± .43 | 6.01 ± 2.54 | .859 / .848 |
| 114/30 | −1.5 | 3.78 ± .70 | 4.99 ± .89 | 9.11 ± 2.55 | .787 / .780 |
| 90/34 | −2.1 | 7.87 ± .97 | 6.71 ± .81 | 3.03 ± 2.06 | .704 / .660 |
| 114/40 | −3.0 | 11.90 ± 1.28 | 11.94 ± .84 | 13.76 ± 1.91 | .406 / .368 |

[Fresh walks](validate.py) used 16 chains per state, 3,000 warmup steps and 896 retained configurations per chain at stride 6. We chose $t=-0.15(r_s-20)$ after looking at exploratory energy slopes, then used new seeds on both sides. These are fresh draws at already screened systems. The fitted density rule is empirical. The 114/40 weight overlap is modest, with peak weights 24 and 31 times the mean. Its direct estimate is especially useful. The 90/34 direct result alone is inconclusive, with a 2.57 SE forward start-group difference in the paired influence statistic. Absolute precision remains sensitive to long walks, trial bias and evaluator checks.

[Uniform compression probes](data/probe.json) used 1,024 uniform points per cell and $B_c=2[\log|\psi(cx)|-\log|\psi(x)|]+2N\log c$. At .14 and .50 all four pairs had zero positive scores. At .85 the 74/30 pair had **7 positives each**, including a corrected maximum of +111. The other three pairs had zero. No new positive cases appeared. These stress tests preclude a blanket safety claim. The calculations use the research C++ evaluator. There is no official verification or new leaderboard result here.

### Derivation and deployment

Use $x=r_{ij}/r_s$, signs $\sigma_i=\pm1$ and $c=4.518888386354951$. For the [transfer family](sweep.py), in scaled coordinates the two radial exponents satisfy $u_p(x;r)=\sqrt r\,a_p(x)+r b_p(x)$ with $r=r_s$. Write $u_s=(u_\parallel-u_\perp)/2$. The pair cusps in these units are $r/3$ and $r$, so $\partial_x\partial_r u_s(0)=-1/3$. We can remove that derivative exactly.

$$
F=\sum_{i<j}\sigma_i\sigma_j f(x_{ij}),\qquad
f(x)=\left.\partial_r u_s(x;r)\right|_{30}+
\frac{x}{3}(1-x/c)_+^{10},\qquad
\psi_t=\psi_0 e^{tF}.
$$

The added term has unit derivative divided by three at contact. Thus $f'(0)=0$. Power ten is the highest power of this form fitting the original degree-eleven polynomial. The entire correction equals $(x-c)^3\sum_{j=0}^8 w_jx^j$ inside the cutoff and zero outside, with $cw_1=3w_0$. The two spin channels receive equal and opposite shifts. The real-space change fits the existing eight free coefficients per channel, with **no additional inference work** for a compatible bare parent. The [derivation in code](tangent.py) and [C++ gradient](tangent.cpp) use the transfer polynomial directly. The log ratios were checked against reevaluation of modified parameters.

The [74/30 pin](https://github.com/jjoshua2/open-problems/tree/156a5c4fec25a8f761d494622b182515557af410/research/heg2d-rs50/neural/HEG2D-size/submission-74b30-layer2) and [114/30 pin](https://github.com/jjoshua2/open-problems/tree/478376d6373c8df1a0f21325f6a0391a8afa500b/research/heg2d-114b30/submission-114b30) match the original SJB parameter arrays to $2.85\times10^{-14}$, including the cutoff. **The complete PRs #95 and #141 add shadow transformations.** Their gains have not been measured. In those evaluators, `patch(params,rs,t)` modifies the innermost recovered coordinates. To test the physical-space direction instead, add `t*feature(xp,y.reshape(n,2)/rs)` once at the final positions. Differentiate in physical coordinates including every recovery for the inner test. Keep these two experiments separate. Start with #141, which has a single recovery layer.

### Choose the direction on each parent

With $K=5\,10^5/(Nr_s^2)$, $Q=K|\nabla F|^2$ and $E$ the true parent local energy, use $C=0$. If the parent already includes a log correction $U$ evaluated by integration by parts, use $E=E_{\rm base}+K|\nabla U|^2$ and $C=K\nabla U\cdot\nabla F$. Centring $F$ changes only normalization. The exact reweighted quotient and its quadratic step are

$$
 E(t)=\frac{\langle e^{2tF}(E+2tC+t^2Q)\rangle}{\langle e^{2tF}\rangle},
 \qquad t_*=-\frac{\langle\delta E\,\delta F+C\rangle}
 {\langle Q+2\delta E\,(\delta F)^2+4C\,\delta F\rangle}.
$$

Fit on a training set, evaluate both signs and the proposed step on other chains, and resample directly where overlap is poor. [Split-sample fits](data/fit.json) use disjoint groups of whole chains for fitting and scoring. These splits reuse exploration banks, so only the coefficient fit is held out. The direction was known when revisiting earlier states.

| Parent | Fitted $t$ | Scored gain | Gain with fixed −1.5 |
|---|---:|---:|---:|
| Transferred 74/30 | −1.692 | 4.42 ± .86 | Fresh comparison above |
| Transferred 114/30 | −1.611 | 6.71 ± .94 | Fresh comparison above |
| Earlier local 74/30 | +1.500 | 1.77 ± .70 | −9.53 ± .53 |
| Compact 74/30 | +.963 | 1.10 ± .26 | −7.28 ± .65 |
| Star 74/30 | +.422 | .04 ± .34 | −4.80 ± .80 |
| Panel 42/30 | +.458 | .41 ± .14 | −5.06 ± .31 |

The last four fixed steps are [physical-space additions](data/other.json) on different parents. This sign change is large. For the full shadow models run a short slope test before spending time on direct validation. For the star model devote further effort to a different direction.

## Which part of the spin signal survives?

[Smith et al.](https://arxiv.org/abs/2405.19397) motivate looking at short-range nematic spin correlations. Our scalar band contrast and six-neighbor residual probe different aspects of the walks. Neither measures thermodynamic nematic order.

### A spectral change with a local origin

Define $S_s(q)=|\sum_j\sigma_j e^{iqx_j}|^2/N$ in scaled coordinates. Take $D$ to be its average on $1\le |q|<1.8$ minus its average on $2.5\le |q|<3.3$, counting every vector. These bands were chosen retrospectively. The 74-electron endpoints predict a change of .22834 ± .00819 between 20 and 40. Linear interpolation in $\sqrt{r_s}$ predicts $D(34)=-.00163\pm.00484$. We froze the change before generating the 58, 90 and 98 walks. Their eight Fourier coefficients interpolate in $1/\sqrt N$ between the 74 and 114 seeds, extrapolating for 58. All three use the same transferred radial and backflow form.

| N | $D(40)-D(20)$ | Contribution from pairs closer than 2.75 | $D(34)$ |
|---:|---:|---:|---:|
| 26 | .2533 ± .0137 | .1982 ± .0087 | — |
| 58 | .2031 ± .0107 | .1822 ± .0077 | −.0160 ± .0069 |
| 74 | .2283 ± .0082 | .1915 ± .0048 | −.0070 ± .0054 |
| 90 | .2299 ± .0074 | .2002 ± .0049 | −.0442 ± .0076 |
| 98 | .2198 ± .0079 | .1941 ± .0048 | −.0392 ± .0044 |
| 114 | .2232 ± .0074 | .1949 ± .0059 | −.0009 ± .0072 |

[All bands and pair sums](data/bands.json). The changes roughly transfer. The absolute prediction fails at 90 and 98. The sign crossing depends on both the finite reciprocal grid and the amplitude. On fresh 114/40 walks the original state gives **+.0525 ± .0050**, the lower-energy one **−.0826 ± .0065**. The corresponding 74/30 values are −.0389 and −.1141, while the earlier star model gives −.1819 ± .0063.

For a difference of normalized band weights $w_q$, the self term cancels exactly. This gives a spatial diagnostic with no radial continuum approximation.

$$
D=\frac2N\sum_{i<j}\sigma_i\sigma_j\,K_N(x_{ij}),\qquad
K_N(x)=\sum_q w_q\cos(q\cdot x).
$$

The [FFT interpolation](bands.cpp) splits by minimum-image separation. Recombining the pieces agrees with direct charge and spin sums within $8.0\times10^{-7}$ per configuration. Pairs inside 2.75 supply **84–90%** of the net increase at 58–114. At 114 their same-spin contribution is +.0778 and the opposite-spin contribution is +.1172 after applying the spin sign. Pairs inside 4 supply .2229 of .2232. Signed cancellations between bins remain possible.

The mechanism can be checked without a fit. At fixed scaled positions the bare transfer family has $\log|\psi_r|=\mathrm{const}(x)+\sqrt r\,A(x)+r B(x)$ up to a position-independent constant. Slater and backflow do not change with $r$ in these coordinates. Thus $s=A/\sqrt r+2B$ is the unnormalized log-density derivative and

$$
D'=\operatorname{cov}(D,s),\qquad
D''=\operatorname{cov}\left(D,(s-\langle s\rangle)^2-\frac{A}{2r^{3/2}}\right).
$$

[Score decomposition](data/derivative.json) splits the pair derivative into its spin half-difference and charge half-sum, plus the Fourier charge derivative. Spin supplies **100.8 ± 1.8%** of the net slope at 74/30 and **99.2 ± 2.8%** at 114/30. Fractions above one mean that other contributions oppose the change. This measures the chosen parameter path. A fully reoptimized ground-state derivative can differ. The local power diagnostic $1+rD''/D'$ is noisy and does not justify a universal exponent.

### Did the local residual dip at 37?

Use the [full exterior exchange control](../shells/exterior.py). For six nearest angularly sorted neighbors, condition on two or four matching the central spin. In each sector subtract the conditional free-Slater probability of two minority neighbors three slots apart from the observed indicator. Denote the difference of the four- and two-match residual means by $a$. Results below are percentage points.

The first 114 walks gave $a_{37}-(a_{34}+a_{40})/2=-.771\pm.315$. A fresh 24-chain repeat at each density gave −.394 ± .231. On the [repeat 37 bank](data/transferrep114_37.json), reweighting to both endpoints using $2[(\sqrt{r'}-\sqrt r)A+(r'-r)B]$ for the log weight gives **−.0021 ± .0067** with ESS fractions .873 and .895. The repeat 34 and 40 banks give −.0026 ± .0100 and −.0147 ± .0149. The original 37 bank gave +.0190 ± .0140. Pairing cancels much of the sampling variation. This rules against a large sharp dip within this smoothly transferred family. A competing branch is outside this test.

## Why a soft spin mode can be a misleading answer

For a log-amplitude perturbation $t^TF$, let $g=\partial_t a$, $G=\langle\nabla F\cdot\nabla F^T\rangle$ and $\mathcal C=2N g^T G^{-1}g$. The kinetic-only minimum cost for a small displacement $\epsilon$ in $a$ is $\epsilon^2/(r_s^2\mathcal C)$ Ha/e. A small wavevector reduces gradient cost, but the coupling $g$ also matters. For one complex mode with spin sum $\rho_s$ and charge sum $\rho_c$,

$$
|\nabla S_s(q)|^2=2q^2\left[S_s(q)-\mathrm{Re}\{\rho_s(q)^{*2}\rho_c(2q)\}/N^2\right].
$$

[Analytic gradients](metrics.py) also retain cross terms for shell averages. The scalar amplitude response here is distinct from spin-twist stiffness, a spin-wave dispersion or a thermodynamic susceptibility.

Squaring a noisy gradient adds $\operatorname{tr}(G^{-1}\mathrm{Cov}(\hat g))$ before the $2N$ factor, for fixed $G$ and unbiased $\hat g$. In [512 subsamples per bank](data/noise.json), each with 1,024 configurations and a metric estimated on 32, **shuffling the target** still gave at least 90% apparent long-wave share in 27%, 32% and 31% of trials at 26/20, 30 and 40. These are overlapping subsamples on our parents and our definition of the local features. They test the estimator and do not reproduce another group's walks. The supplied exploratory table itself gives a 30-density local/LR cost ratio of 2.47 and an LR share of 89.8%.

[Chain cross products](analyze.py) use $2N\sum_{a\ne b}g_a^T\bar G^{-1}g_b/[B(B-1)]$ for $B$ chains, with within-chain ratio gradients and a shared metric. This removes the leading squared-noise term. A shared estimated inverse, finite-chain ratios and residual autocorrelation can still bias it. Negative estimates are possible. Recompute the metric and contractions in each chain jackknife.

| Feature space on [star74](data/extendedstar74.json) | Estimated $\mathcal C$ |
|---|---:|
| Four local spin powers, $m=1,2,4,6$ | .00164 ± .00139 |
| Spin shells 1, 2, 4 | .00215 ± .01104 |
| Both | .00337 ± .01100 |
| 22 local distinct-neighbor contractions | .24731 ± .01528 |
| Increment from adding the spin shells to those 22 | .00246 ± .01041 |

For the 15 matched parents the ratio of long-wave response to that of the 22 local contractions ranges from −.038 to .034. This is evidence about a **local conditional observable**. It leaves open a long-wave instability in other observables. The lowest-shell $S_s$ at 74 is .236, .238 and .236 at 20, 30 and 40. At 114 it is .178, .214 and .204. Different $N$ sample different $q_{\min}$.

### Exact six-site selection rule

For a regular hexagon of unit bonds, write $s_j=\sigma_i\sigma_j$, $Z=\sum s_j=2p-6$ and $F_m=|\sum s_j e^{im\theta_j}|^2$. In sector $p=2$ or $4$, with minority separation $d=1,2,3$ in slots, $F_m=8[1+\cos(m d\pi/3)]$ for $m=1,2,4$. These powers are invariant when all six signs invert. The fully signed four-electron contraction has different symmetry.

$$
D_{ms}=\sum_{j,k,l\ {\rm distinct}}s_js_ks_l\cos[m(\theta_j-\theta_k)]
=Z(F_m-4),\qquad
\boxed{D_{2s}=24\,\mathrm{sign}(p-3)\,\mathbf 1_{d=3}}.
$$

Summing the spectator first gives $Z(F_m-6)$ and two excluded-index terms of $+Z$ each because the unsigned harmonic sums vanish. Thus the sum of the two conditional $D_{2s}$ means divided by 24 is precisely the difference in straight probabilities, also after conditional subtraction on an ideal ring. [All 30 assignments](noise.py) passed enumeration. Fluid distortions, weights and overlapping neighborhoods break this ideal reduction. On a triangular shell this identifies a missing symmetry channel without assuming nematic order.

A rounded single direction suggested by the earlier fitted coefficients is

$$
V=-D_{1s}+\tfrac12D_{2s}+\tfrac13D_{1d}-\tfrac14D_{1\mathrm{pair}} .
$$

The last two sign only the spectator or only the dipole pair. Use the wide window and [the same normalization](../shells/star.py). This one scalar retains **85.7–91.6%** of the 22-feature kinetic response across the 15 parents. Its first two terms retain 70.0–80.0%. The earlier [fixed 22-component direction](../shells/data/direction.json) retains 95.1–98.7%. These are point estimates of response ratios, not energy gains. See [reduction](reduce.py) and [74/30 example](data/reducedbare74_30.json).

Using the actual even energy change under ±.008 along that fixed direction and dividing by the squared half-response gives $r_s^2\Delta E_{\rm even}/(\delta a)^2$ in Ha/e, with $a$ a fraction. The [repeat 34](data/extendedrep114_34.json), [37](data/extendedrep114_37.json) and [40](data/extendedrep114_40.json) values are **3.83 ± .33, 3.76 ± .28, 3.77 ± .29**. The 74 values at 20, 30, 34, 37, 40 are 5.16, 4.51, 3.88, 3.87, 3.46. Half steps are archived alongside. The even cost removes the linear energy slope on these incompletely optimized parents.

## Two checks beyond the square

### BCC commensurability and the 3D shell ratio

For a simple-cubic box containing $m^3$ conventional BCC cells, $N=2m^3$. With $m=3$, each spin occupies exactly the 27 integer momenta in the cube $\{-1,0,1\}^3$, a closed shell through $n^2=3$. No static strain penalty remains. [Ewald and phonon calculation](crystal.py) gives

$$
E_{54}^{\rm harmonic}/N=-0.895929255681764/r_s+1.309453487695926/r_s^{3/2}\ {\rm Ha}.
$$

At 90 this is −8421.12 µHa/e. The finite-cell harmonic sum removes three translations. The full Hessian and the lattice Fourier blocks agree, with the sum of squared frequencies equal to 3 for each nonzero character. Two Ewald splittings agree within $10^{-11}$. [Six sizes](data/bcc.json) include a diagnostic adding $\sqrt3/(2N)$ for a missing longitudinal mode. This is not a full finite-size correction. The harmonic estimate omits anharmonicity, exchange and any optimization of a quantum crystal trial state.

[Common-parent 3D test](cube.py), using 16 × 640 observations at each point. The wide window peaks at 1.905 and ends at 3.30, the tight one peaks at the BCC first shell and ends at 2.40. The image column uses the [exact decomposition](../shells/README.md) of the wide gradient projection. Values are dimensionless.

| N | Wide $\beta_K$ at 30 | Image term | Tight at 30 | Wide at 90 | Tight at 90 |
|---:|---:|---:|---:|---:|---:|
| 14 | .02208 | −.07082 | .06014 | .02251 | .05811 |
| 38 | .04366 | +.000475 | .06856 | .04528 | .06854 |
| [54](data/cube54_30.json) | .03797 | +.00000038 | .07052 | .03946 | .07108 |
| [66](data/cube66_30.json) | .03859 | effectively zero | .07002 | .04010 | .07079 |

The 54 and 66 results are close in magnitude but statistically distinguishable in several comparisons. At 54/30 the tight ratio is .07052 ± .00011. Reducing the cutoff to 1.93 gives .08813 ± .00021. The ideal BCC second shell lies at about 2.031. Geometry alone cannot set a fluid coefficient. For 3D run 54 first, then 66 for size sensitivity. These are exploratory fluid walks retaining the 14-electron short-range cutoff and interpolating $Nq^2p(q)$ at four shells. The 38/30 energy time split is 3.68 SE. These walks are unsuitable for ranking optimized phase energies.

### A compact Laplacian for the monotone log continuation

Gemini's coefficients follow by subtracting the series for $\operatorname{atanh}(u)$ from $u/\sqrt{1-u^2}$. Let $h=(1+v^2)^{-1/2}$, $u=vh$, $a_j=\binom{2j}j/4^j$, $c_j=a_j-1/(2j+1)$ and $b_k=(2k+1)c_k$. For $k\ge0$,

$$
\ell_k=\operatorname{asinh}(v)+\sum_{j=1}^k c_j u^{2j+1},\quad
\ell_k'=h\left(\sum_{j=0}^k a_j u^{2j}-b_k u^{2k+2}\right),\quad
\boxed{\ell_k''=-u^{2k+1}h^2[1+(2k+3)b_kh^2]} .
$$

Differentiate using $u'=h^3$ and $2j a_j=(2j-1)a_{j-1}$. All interior powers cancel. The slope is positive by the original sum and maximal at zero by the curvature formula, hence at most 1. The tail shift is $\mathrm{sign}(v)\sum c_j$. Use $\nabla^2\ell=\ell'\nabla^2v+\ell''|\nabla v|^2$. This bound applies to the scalar continuation. It gives no bound of one on the whole wavefunction drift or on compression scores.

[Orders 0 through 8](data/gates.json) passed derivative checks to $10^{-8}$. With fixed [74/30 weights](../shells/star74_30.npz), order 3 saves .083 ± .036 on the local scoring half, .064 ± .016 on the star walks and .047 ± .018 on the compact walks versus order 1, in µHa/e. Going to 8 instead of 3 adds about .010 on the star walks. In 3D 14/30 the difference was unresolved. At .85 contraction, orders 1, 3 and 8 all had three positives in 1,024 probes, with maxima near 55. No positive cases were added relative to the local parent. Prioritize the spin refit before this smaller gain.

## Reproduction and interpretation

Run `python stiffness/check.py` from the research directory for archive checks. Run `bash stiffness/replay.sh` in a disposable checkout to regenerate using Python, NumPy, SciPy, C++17 and OpenMP with the earlier replay dependencies. Caches go to `../banks`. Use a clean cache for a full replay. The CPU samplers use fixed seeds. Different numerical libraries and machines can change MCMC paths. Individual scripts and the archived checks were exercised during this round. The full chain from an empty checkout was not rerun end to end.

The initial [15 systems](items.sh) used 16 chains of 1,024 samples through 98 electrons and 768 at 114, with 2,304 warmup steps and stride 6. Repeat 114 banks used 24 × 1,024 with 3,200 warmup steps. The exploratory 114/25 and 114/30 log-amplitude R-hats were 1.0115 and 1.0106. Energy, time, start and overlap diagnostics are included. Low-overlap distant densities in the transport files are diagnostics only. The 3D and square-wave calculations here do not optimize nodes.

The most useful follow-up is to refit the spin direction separately in each complete fluid and localized ansatz, then compare long-distance disjoint orientational correlations, charge peaks and spin structure on matched cells and twists. A local spin pattern can survive even when a spectral crossing disappears. No thermodynamic phase, transition density or loss of quasiparticle weight follows from these results.

