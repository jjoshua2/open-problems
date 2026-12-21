# Why the shell ratio moves, and how sensitive the spin signal is

Two different optima happen to be close in the square fluid. The energy fit at 74/30 gives **0.16408 ± 0.00244**, consistent with 1/6. Its gradient cancellation optimum is **0.14308 ± 0.00018**. An isolated triangular shell instead gives 1/5 for the static ratio and 0.215625 for the harmonic gradient projection under independent small displacements. An exact calculation below shows where dimension enters. The fluid needs additional information about its correlations, its periodic cell and the trial state.

The most consequential observation for the intermediate phase is that **a small amplitude change can erase the local spin excess for less than one microhartree per electron** in the present family. An energy comparison alone has little power to decide this issue.

## Research checkpoints

Energies and gains are in µHa per electron. Positive gains reduce energy. Uncertainties are one sampling SE with the chain as the independent unit. Fits and architecture screens reuse earlier exploratory banks. The estimates exclude model selection and trial-state bias.

| Cell and model | Relative to | Paired gain | Evidence |
|---|---|---:|---|
| [74/30 weights](star74_30.npz) with [square evaluator](state2.py) | [compact](../order/compact74_30.npz) | 3.905 ± .569 | [Forward reweight](data/confirmcompact74.json), ESS fraction .916 |
| Same, new chains | compact | **4.405 ± .609** | [Reverse reweight](data/draw.json), ESS .908 |
| Same, new chains | [local](../melt/README.md) | 20.32 ± 1.28 | Reverse reweight, ESS .704 |
| [14/30 weights](star14_30.npz) with [cubic evaluator](state3.py) | [TCS](../order/tcs14_30.npz) | .356 ± .080 | [Held-out chains](data/qdraw.json), allfifth |
| Same, different seed and nodes used for sampling | TCS | **.289 ± .062** | [Reweight](data/confirmtcsQ.json), ESS .993 |

For 74/30, the new 16 chains used 2,000 warmup steps and 896 retained configurations each, stride six, with alternating uniform and compressed starts. Mean acceptance was .669, log R-hat 1.0032 and energy R-hat 1.0016. The paired improvements against compact were 4.70 and 4.11 by start and 4.56 and 4.25 by time half. The new direct energy was **−31825.84 ± 1.81**. Subtracting independent direct means gives a less precise gain of 4.02 ± 2.70. The paired comparisons share states and should not be added or averaged as independent measurements.

[Muse's PR 95](https://github.com/quantum-many-body-leaderboard/open-problems/pull/95) reports −31873.5 ± 8.6 on a different 74/30 parent. These research weights remain above that estimate. [PR 141](https://github.com/quantum-many-body-leaderboard/open-problems/pull/141) concerns 114/30. We had no saved walks for either submission. The 3D result uses reweighting on both banks, including the earlier kinetic discrepancy on the original-node bank. Neither candidate has official verification or a JAX AD run. The [portable checks](data/package.json) compare NumPy log values and the new amplitude gradient against C++ in float64, with maximum errors below 3e−11 and 2e−10.

## Three questions about 1/6

### 1. What does a regular shell give?

Use [the ordered distinct-neighbor contractions](../order/README.md) $D_0,D_1$ with three neighbors of a common center. For one shell of $z$ equally weighted bonds of weight $w$, put $e_j=\hat r_j$. Summing out the spectator leaves $z-2$ choices for each ordered pair. Thus

$$
\frac{D_1}{D_0}=\frac{|\sum_j e_j|^2-z}{z(z-1)} .
$$

If the vector sum vanishes, $D_1+D_0/(z-1)=0$. Its first variation also vanishes. The variation of the squared vector sum is zero. The two radial variations are $-3(z-2)w^2\sum_j\delta w_j$ and $3(z-1)(z-2)w^2\sum_j\delta w_j$. For six neighbors this predicts 1/5. A nonzero angular imbalance with squared sum one would give a **static cancellation coefficient** of 1/6 for six equal weights. There is no such constraint on the walks.

### 2. What survives when all first derivatives vanish?

At a perfect Bravais lattice the global gradient ratio can be 0/0. For a small displacement vector $u$ of covariance $\Sigma$, the leading kinetic projection is

$$
\beta_{\rm harm}=-\frac{\operatorname{tr}(H_0 H_1\Sigma)}
{\operatorname{tr}(H_0^2\Sigma)},\qquad H_a=\nabla^2D_a.
$$

Here is a closed form for an isolated isotropic nearest shell with spacing $a$, unit peak weight, $w'(a)=0$, $a^2 w''(a)=-12$, as in our radial envelope. Require a cutoff that excludes further shells and is flat through second order at the peak. Define $P_{ij}=e_{ij}e_{ij}^T$ and

$$
 u^TLu=\sum_{i,j\sim i}(u_i-u_j)^TP_{ij}(u_i-u_j),\quad
 (Bu)_i=\sum_{j\sim i}(I-P_{ij})(u_i-u_j).
$$

The first sum counts directed bonds. The quadratic part of $D_0$ is $-18(z-1)(z-2)u^TLu/a^2$. In $D_1+D_0/(z-1)$ this radial term cancels and the remaining quadratic part is $(z-2)|Bu|^2/a^2$. The surviving term comes from rotating the bonds, even when the radial envelope is stationary.

For independent isotropic displacements put $A=z/d$, $C=z-A$ and let $T$ count **ordered** equilateral first-neighbor triangles at each site. The traces per site are $4(dA^2+z)$ for $L^2$ and $2[A(dC^2+z(d-1))-3T/8]$ for $LB^2$. To see this, use diagonal blocks $2AI,CI$ and off-diagonal blocks $-2P,-(I-P)$ for $L,B$. A return along one edge gives $P(I-P)=0$ in the mixed product. Each three-edge loop contributes $\operatorname{tr}[P_a(I-P_b)(I-P_c)]=3/8$. This yields

$$
\boxed{\displaystyle
 \beta_{\rm harm}=\frac{1}{z-1}\left(1+
 \frac{A[dC^2+z(d-1)]-3T/8}{36(dA^2+z)}\right).}
$$

| Lattice | d | z | T | Static | Harmonic | Numerical Hessian |
|---|---:|---:|---:|---:|---:|---:|
| Triangular | 2 | 6 | 12 | .200000 | .215625000 | .215625000 |
| BCC | 3 | 8 | 0 | .142857 | .179413179 | .179413180 |
| FCC | 3 | 12 | 48 | .090909 | .126515152 | .126515152 |

[Independent scalar finite differences](harmonic.py) on periodic primitive graphs agree within 7e−10 after step extrapolation. [Raw checks](data/harmonic.json). This is a benchmark with a specified covariance. Correlated phonons require the trace with their actual covariance. For BCC the second shell is at about 2.03 in spacing units, so even the proposed 2.40 cutoff admits it.

### 3. Why does energy prefer nearly 1/6 here?

Set $F=(D_0,D_1)-\langle(D_0,D_1)\rangle$, $K=5\,10^5/(Nr_s^2)$, $G_{ij}=K\langle\nabla F_i\cdot\nabla F_j\rangle$. The pure gradient optimum is $\beta_K=-G_{01}/G_{00}$. With a reference amplitude correction $U$ evaluated by integration by parts, use $c_i=K\nabla U\cdot\nabla F_i$, $E=E_{\rm bare}+K|\nabla U|^2$, $\delta E=E-\langle E\rangle$. For a true local energy use $c=0$ and $E=E_L$.

$$
 b=\langle\delta E F+c\rangle,\quad S=\langle FF^T\rangle,\quad
 H=G+\langle\delta E FF^T+Fc^T+cF^T\rangle .
$$

The exact sampled Rayleigh quotient for **linear** multiplier $1+t^TF$ has shift $(2b^Tt+t^THt)/(1+t^TSt)$. With its minimizing shift $\lambda$, write $M=H-\lambda S$. Stationarity gives $Mt=-b$ and

$$
 \beta_E=\frac{t_0}{t_1}=-\frac{M_{01}}{M_{00}}-\frac{b_0}{M_{00}t_1}.
$$

The first term measures curvature coupling. The second measures the remaining radial energy gradient. At 74/30 on the local parent these are **.142796 + .021281 = .164077 ± .002441**. They are correlated. The ratio is 1.06 SE from 1/6. Fitting 1/6 instead of a free ratio changed the held-out gain by −.002 ± .028. Fixing 1/5 lost 1.50 ± .39. The multipliers used for final scoring are positive nonlinear continuations, so the stationary equation supplies a direction for them. For $v=t^TF$, the reweighting factor is $W=e^{2\ell(v)}$ and the quantity averaged with that weight is $E+2\ell'(v)c^Tt+\ell'(v)^2 K|\nabla v|^2$. On walks with a previous log multiplier, use the log difference and its full gradient in this expression. Omitting the cross term biases the comparison.

[Leave-one-training-chain-out ratios](data/response.json) show the dependence on the parent. At 26, 42 and 74 electrons at $r_s=20$ they are .1713 ± .0124, .1688 ± .0073 and .1680 ± .0126. At 42/30 the ratio is .1422 ± .0041. At 74/30 before the local correction it is .1416 ± .0025. In 3D after fitting TCS the dipole coefficient is near zero and its ratio is ill-conditioned. Fit both coefficients directly. A cheap approximation $t=-G^{-1}b$ gives .16263 on 74/30. The full two-dimensional matrix solve needs only a few additional moments.

## Separating the window from periodic images

For each center write $w_j$ for the sum of image weights, $b_j$ for the sum of image vectors, $M=\sum_jw_j$, $A=\sum_jb_j$ and $B=\sum_jw_jb_j$. Sum each expression below over centers.

$$
 P=\sum_j(M-2w_j)|b_j|^2,\qquad R=M|A|^2-2A\cdot B,\qquad D_1=R-P .
$$

Let $P_s$ replace $|b_j|^2$ by $w_j^2$. With $\Pi(X)=\langle\nabla D_0\cdot\nabla X\rangle/\langle|\nabla D_0|^2\rangle$, the following decomposition is exact.

$$
 \beta_K=\Pi(P_s)+\Pi(P-P_s)-\Pi(R).
$$

| Parent | Scalar | Image vector correction | Imbalance | β kinetic | Narrow β | Wide → narrow cancellation |
|---|---:|---:|---:|---:|---:|---:|
| [74/30 local](data/direct74.json) | .14605 | 0 | −.00298 | .14308 | .16752 | 71.9% → 79.3% |
| [3D 14/30 TCS](data/qdraw.json) | .08981 | −.07049 | +.00381 | .02313 | .06259 | 19.1% → 33.2% |

The middle term isolates the loss of vector length when images have different directions. The other terms also depend on periodic geometry. To change only the grouping, we [tiled 1,024 cubic configurations](images.py) into $2^3$ copies at the same density, leaving every bond vector fixed and giving periodic copies distinct labels. All images of one label must be combined in the **physical** 14-electron calculation. The tiling is a geometric control with locked copies, never an independent 112-electron simulation.

| [14/30 same positions](data/imagesqdraw.json) | Grouped β | Separate β |
|---|---:|---:|
| Original window | .02297 | .04762 |
| Change peak only | .02908 | .05156 |
| Change cutoff and width only | .04817 | .06653 |
| Change both | .06355 | .07036 |
| Support inside half-box, cutoff 1.93 | .08204 | .08204 |

The wide separate value also remains close to .048 at [60](data/images14_60-1.json) and [90](data/images14_90-1.json). A dimensional exponent inferred from the old 14-electron cube and 74-electron square would absorb a cell artifact.

We used $w=u^3e^{3-3u} t^3(10-15t+6t^2)$, $u=(r/a)^2$, $t=\mathrm{clip}((r_c-r)/h,0,1)$. The original window is $(a,r_c,h)=(\sqrt{2\pi/\sqrt3},3.30,1)$. The narrower ones take $h=r_c-a$ with the triangular peak and 2.75 cutoff or $a=(\sqrt3/2)(8\pi/3)^{1/3}$ and 2.40 cutoff in 3D. On identical held-out walks with a free two-coefficient fit and the old multiplier, narrowing reduced the 74/30 gain from 17.07 ± .92 to 6.96 ± .59 and [3D round two](data/14_30-2.json) from .272 ± .065 to .005 ± .009. The TCS parent leaves only .045 ± .024 and .052 ± .027 respectively. Retain both scales if affordable.

## A hierarchy of amplitude terms at pair cost

For fixed center and vector or flattened tensor $X_j$, the ordered sum of two vector-weighted neighbors and $p$ other neighbors, all distinct, is

$$
 p![t^p]\ \prod_j(1+t w_j)
 \left[\left|\sum_j\frac{X_j}{1+t w_j}\right|^2-
 \sum_j\frac{|X_j|^2}{(1+t w_j)^2}\right].
$$

Expand as a formal series at zero. Each ordered pair removes its own two factors and the remaining product chooses the spectators. At fixed order this costs $O(N^2)$ for the complete system, including the [analytic first derivatives](moments.cpp). No claim about the cost of the entire determinant or AD Laplacian follows. With p=1 use scalar, vector and normalized traceless tensor $\sqrt{d/(d-1)}w(ee^T-I/d)$, individually accumulated over images. With p=2 use scalar and vector. The [portable implementation](star.py) uses both windows and 11 coefficients per window.

| Per-window index | Content |
|---|---|
| 0–2 | Charge scalar, dipole, quadrupole |
| 3–5 | Same three with all three edges signed by $s_i s_j$, giving four spin labels |
| 6 | Charge dipole pair and signed spectator |
| 7–8 | Five-electron scalar and dipole |
| 9–10 | Signed dipole or quadrupole pair with unsigned spectator, giving two spin labels |

The full diagnostic arrays also contain P at index 9 and scalar P at 12, so the last two physical channels use indices 10 and 11 there. [Explicit enumeration and finite differences](data/checks.json) check all diagnostic contractions in both dimensions. These are distinct-index moments. Statistical connected cumulants would require additional ensemble subtractions.

For centered score $v$, [the new log multiplier](star.py) is

$$
 \ell(v)=\mathrm{asinh}(v)+\frac{v^3}{6(1+v^2)^{3/2}},\qquad
 \ell'(v)=\frac{1}{\sqrt{1+v^2}}+\frac{v^2}{2(1+v^2)^{5/2}} .
$$

The old half-log polynomial reverses slope below −.5, reached by 3.73% of the old 74/30 fixed scores on test. Plain asinh is monotone but $e^{\mathrm{asinh}(v)}-e^v$ starts at $-v^3/6$. The correction above gives $\ell(v)=v+O(v^5)$ and retains logarithmic tails. This global nonlinear function is not extensive. Recenter and refit on each size. Against compact at fixed old coefficients, [asinh saved 1.66 ± .17, the corrected form 1.77 ± .19, and a pure exponential 1.80 ± .20](data/confirmcompact74.json). No resolved advantage over the pure exponential is claimed.

With the new multiplier and two wide coefficients as the comparator, five-electron terms gave another **.537 ± .095** in 2D and **.094 ± .031** in 3D on separate walks. Only 3.3% and 3.2% of the wide five-electron gradient norms squared survived projection on the two old directions at 74/30. Conversely 99.88% survived for the fully signed quadrupole. High independence alone is a poor test of energy improvement.

### Which spin channel pays?

Refit on the first half of the local 74/30 and cubic qdraw chains. Freeze parameters, then compare on [compact](data/confirmcompact74.json) and [original-node cubic walks](data/confirmtcsQ.json). Gains below are incremental to a **ten-coefficient geometry fit** over both windows. Each row refits all allowed coefficients.

| Added spin weights at both widths | 74/30 | 3D 14/30 |
|---|---:|---:|
| Signed quadrupole with signed spectator | −.040 ± .040 | −.002 ± .002 |
| Signed quadrupole with unsigned spectator | **.431 ± .107** | .000 ± .002 |
| Signed dipole with unsigned spectator | .788 ± .348 | .047 ± .034 |
| Both with unsigned spectator | 1.050 ± .360 | .045 ± .028 |
| All fully signed channels | .475 ± .236 | .092 ± .052 |
| All channels | 1.245 ± .420 | .095 ± .055 |

The old [2D code](../order/four.cpp) already implemented the fully signed version. The most economical 2D test is to sign only the two tensor edges and leave the spectator unsigned. This produces an effective spin pair coupled to local coordination. Keep the four-spin version separate.

[Two-width tensor backflow](fields.py) was tested using actual perturbed determinants, including a new mixed term that signs only the inner tensor. A quadratic product fit included reoptimization of the ten geometry coefficients. After subtracting the amplitude-only step, the spin, mixed and combined gains were −.410 ± .288, .118 ± .240 and −.280 ± .346 in [3D](data/tensorqdraw.json). At [26/30](data/tensorfresh26.json) they were −.196 ± .263, −.176 ± .129 and −.487 ± .348. This screen gives no reason to carry the nodal change forward. The packaged models change only the amplitude of their respective parents.

## How much does the evidence for an intermediate phase survive?

The motivation is the enhanced local spin nematic correlations reported by [Smith et al.](https://arxiv.org/abs/2405.19397). Our observable is a different finite-cell diagnostic. We cannot locate a phase boundary with these states.

### Hold the exterior fixed

Take the six nearest neighbors in angular order. Condition on exactly two or four matching the center spin. The minority pair is straight when its two slots are opposite. Define the local gap as the fraction straight at four matches minus that at two. The [earlier disk exchange calculation](../order/README.md) integrated over the rest of the system. We now keep **every position and every spin outside the six slots**, including the central spin. The resulting control is exact for the closed-shell free determinants multiplied by any positive spin-independent function of all positions. Spin-dependent Jastrows and backflow can violate it in a conventional liquid.

For each spin species form $U_\sigma$ from the occupied plane waves on its current rows. One solve per species gives all candidate replacement rows. Restricted to the six sites, order the two minority rows first. The two replacement matrices restricted to the columns of the current ring rows are $\binom{I_2}{M}$ and $\binom{J}{I_4}$ in vertical block notation. For a new minority pair $S$ the conditional probability is proportional to

$$
 |\det \binom{I_2}{M}_S\ \det \binom{I_2}{-J^T}_S|^2 .
$$

The second minor is the complementary majority minor up to sign, by block elimination. [Code and direct determinant checks](exterior.py) normalize just 15 products of two-by-two minors per site. After the global solves this is constant work per selected ring for the relabeling. No assumption of independent rings enters the errors.

| 74/30 parent | Raw gap, percentage points | Residual with disk control | Residual with full exterior |
|---|---:|---:|---:|
| [Base](data/exteriorhold74_30.json) | 7.57 | 1.26 ± .28 | .79 ± .26 |
| [Local](data/exteriordirect74.json) | 8.21 | 1.83 ± .37 | 1.08 ± .30 |
| [Compact](data/exteriorcompact74.json) | 8.58 | 2.38 ± .33 | 1.25 ± .30 |
| [New](data/exteriorstar74.json) | 7.65 | [1.41 ± .34](data/pairedstar74.json) | **.70 ± .24** |

The full-exterior residual drops by .482 ± .066 percentage points on [compact walks](data/changecompact74.json) and .398 ± .065 on [new walks](data/changestar74.json) when the amplitude is changed. The geometry-only update shifts it by about .00 and −.01 points. The value is sensitive to which spin terms are allowed. The two exchange controls condition on different information and the difference is not a causal decomposition.

### A variational stress test with a closed-form cost

Let $A$ be the full-exterior residual. At sector $s$ let $N_s$ be its number of sites per configuration, $R_s$ the sum of observed straight indicators minus predicted probabilities, and $a_s=\langle R_s\rangle/\langle N_s\rangle$. For a small log amplitude $t^TF$,

$$
 g=\nabla_t A=2\left\langle F\left[
 \frac{R_4-a_4N_4}{\langle N_4\rangle}
 -\frac{R_2-a_2N_2}{\langle N_2\rangle}\right]\right\rangle .
$$

Minimize $t^TGt$ subject to $g^Tt=\epsilon$. In the retained subspace the exact solution to this constrained quadratic problem is

$$
 t_*=\epsilon\frac{G^{-1}g}{g^TG^{-1}g},\qquad
 C_*=\frac{\epsilon^2}{g^TG^{-1}g}.
$$

This predicts added gradient cost. The actual even energy response can include residual curvature. We measured it by evaluating both signs, $C_{\rm even}=[E(+)+E(-)]/2-E(0)$. The corresponding observable response is $[A(+)-A(-)]/2$. This is a variational sensitivity within the amplitude family. It is not a thermodynamic susceptibility or an excitation gap.

We [estimated the direction](data/direction.json) from the compact bank reweighted to the new state, aiming for .80 percentage points. The new walks were already available and their unperturbed gap was known when choosing the step. The signed responses were evaluated on other configurations than those used for the direction. The same coefficients were used on the other parents with a new centering constant and the same positive continuation.

| Parent | Response, pp | Even cost | Four times half-step cost |
|---|---:|---:|---:|
| [26/20](data/tiltpanel26_20.json) | .821 ± .025 | .920 ± .012 | .919 |
| [42/20](data/tiltpanel42_20.json) | .786 ± .010 | .746 ± .012 | .745 |
| [74/20](data/tiltpanel74_20.json) | .747 ± .013 | .693 ± .014 | .692 |
| [26/30 modes](data/tiltfresh26.json) | .937 ± .025 | .383 ± .010 | .383 |
| [42/30](data/tiltpanel42_30.json) | .842 ± .022 | .287 ± .007 | .287 |
| [74/30 local](data/tiltdirect74.json) | .768 ± .018 | .249 ± .006 | .248 |
| [74/30 new](data/tiltstar74.json) | .806 ± .024 | **.291 ± .012** | .291 |

At 74/30 the gradient prediction was .281. The measured odd energy component was −.152 ± .185. The negative step moves the new residual from .701 ± .243 to **−.111 ± .242** percentage points at a cost of **.443 ± .184** µHa/e, ESS fraction .989. The positive step reaches 1.502 ± .245 at a cost of .140 ± .186. The same nodes support all three. The energy required for this change is well below the uncertainty of the direct absolute energy. The paired test makes it measurable. Finite-size and parent dependence make a fitted density power speculative.

### Does the orientation extend between distinct neighborhoods?

Use only pairs of centers separated by more than the sum of their sixth-neighbor radii. This eliminates shared particles and overlapping disks. Take $H_i$ to be the mean of $e^{6i\theta}$ over six neighbors. Take $A_i$ to be the mean of $e^{2i\theta}$ over the two minority neighbors, with a minus sign in the four-match sector. Use eligible pairs for the latter. The signed spatial average uses the real part of $A_i A_j^*$ or $H_i H_j^*$. A second spin statistic replaces **only** the first factor by $A_i-E_{\rm free}(A_i\mid\mathrm{exterior})$. The other raw factor is invariant under the six-site relabeling. This makes the conditional null exact for the numerator.

For [the new 74/30 walks](data/distancestar74.json), in units of $10^{-4}$, the sixfold correlation is +1.84 ± .70 at separations 5.5–6.6 and −1.06 ± .51 beyond 6.6. Over all disjoint disks it is −.03 ± .51. The distant spin-axis correlation is +2.00 ± 1.53 and its exchange-adjusted value −.18 ± .87. The [compact state](data/distancecompact74.json) has +2.84 ± .72 and −.28 ± .72 for the same two sixfold bins. These are exploratory signed averages over several ranges. The pattern is compatible with short-range oscillations. Neither a positive long-distance plateau nor a thermodynamic decay law is established.

## Reproduce and extend

From the research directory run `bash shells/replay.sh` in a disposable checkout with Python, NumPy, SciPy, C++17 and OpenMP. The script reuses the earlier walks when present and otherwise invokes [the earlier replay](../order/replay.sh). [Regression checks](check.py) also run against the archived JSON alone. No large banks are committed. The portable 2D weights replace the old compact factor on the local parent. The 3D weights extend TCS. Preserve this distinction in any transfer.

For stronger 74/30 and 114/30 states, start with the wide four- and five-electron terms and the two-spin quadrupole with unsigned spectator. Fit on the target, evaluate on independent chains, then add the second width and remaining channels. Measure the full-exterior residual and the cost of changing it at matched density, twist and cell geometry in liquid and localized starts. The square closed-shell exchange code needs a different orbital basis at nonzero twist or in other cells. A phase claim still requires competing crystal and fluid energies, size scaling, translational correlations and independent precision checks. A loss of quasiparticle residue was not measured.

The underlying models use the patunz SJB implementation, Grok's 3D and angular work, and the earlier transfer research with Muse. Gemini suggested the normalized window, asinh, the mixed tensor and revisiting the five-electron terms. Results here come from separate calculations on project walks.

