# A lower bound from the gradient of the periodic potential

This independent derivation uses the density-one conventions of
[QUANTUM.md](https://github.com/jjoshua2/open-problems/blob/ba4097d528fdbd5b33915b72d8e44c676bd4b4eb/research/wigner-gaussian/QUANTUM.md).
Write $a=(4/3)^{1/4}$, $\ell=\sqrt\pi r_s$, $d$ for the shortest scaled period and
$\delta=\ell\langle H_{\rm phys}\rangle/N-w_A$. The planar kernel is the mean-zero periodic
$1/r$ potential with regular self energy, and the kinetic energy is in Hartrees. The statements
hold for finite-energy normalized pure or mixed states with arbitrary spin populations.
They also apply to the infimum in each sector.

**Finite result.** For $d>3a$ and $r_s>0$,

$$
 \delta\ \ge\ \frac{11/50}{43/2+\sqrt{(43/2)^2+2\ell/(36\kappa)}},
 \qquad \kappa=39/640. \tag{F1}
$$

In particular $\delta\ge 0.09/\sqrt{r_s}$ for $r_s\ge625$. Divide by $\ell$ for Ha/e.
The only non-elementary comparison input is the sharp Gaussian comparison giving
(1)–(2) of [RIGIDITY.md](https://github.com/jjoshua2/open-problems/blob/ba4097d528fdbd5b33915b72d8e44c676bd4b4eb/research/wigner-gaussian/RIGIDITY.md).
We do not use the first-shell curvature argument. A weaker bound relative to the
cell's own classical minimum needs no Gaussian comparison.

**Dilute limit.** If $r_s\to\infty$ and $d\to\infty$, define
$T=\sum_{p\in A\setminus\{0\}}|p|^{-3}$ for the unit-density triangular lattice. Then

$$
 \liminf \sqrt{\ell}\,\delta\ \ge\ \frac{\sqrt T}{4}. \tag{F2}
$$

This last bound uses the Gaussian subset estimate (3) in addition. It holds uniformly
in cell shape, with the stated condition on $d$. The same lower bound applies after a
thermodynamic liminf on growing squares followed by the dilute limit (take a diagonal
sequence approaching the two liminfs). In Ha/e the coefficient on $r_s^{-3/2}$ is
$\sqrt T/(4\pi^{3/4})$. These are lower bounds only.

## 1. The move that pays for the squared field

Let $V=Nw(X)$ in scaled units, $D=V/N-w_*$, where $w_*$ is any classical lower
bound per particle for this cell. We first work pointwise at distinct positions.
Write $g_i=\nabla_iV$, $M_i=\nabla_i^2V$ and

$$
 A_i=\operatorname{tr}M_i
 =\sum_{j\ne i,\lambda\in\Lambda}|x_i-x_j+\lambda|^{-3},\qquad
 Q_i=\max(H,A_i),\quad H>0.
$$

The Hessian of the mean-zero periodic kernel off its poles is the image sum of
the free Hessian. Indeed two derivatives kill the constant background in the
Gaussian representation. The integral of the absolute second derivatives of a
single Gaussian against $t^{-1/2}dt$ is bounded by $C|x|^{-3}$ by scaling, locally
summable over images away from the poles. This also justifies differentiation
in distributions there. The regular self term is constant. The free Hessian has
eigenvalues $2/r^3,-1/r^3$ in the plane, so
$\|M_i\|\le2A_i$ and $|\nabla_i A_i|\le3A_i^{4/3}$, using
$\sum r^{-4}\le(\sum r^{-3})^{4/3}$. No absolutely convergent sum of bare gradients
is required.

Choose $R>0$, define $u_i=g_i/(R Q_i^{2/3})$ and put

$$
 v_i=\frac{u_i}{\sqrt{1+|u_i|^2}},\quad z_i=|v_i|,\quad
 B_i=R Q_i^{-1/3}v_i .
$$

Thus $g_i\cdot B_i\ge Q_i |B_i|^2$ and $|B_i|\le Rr$ for every separation $r$ involving
$i$ and another label, with any image. Move all labels along $X-tB(X)$, keeping the
initial $B$ fixed, for $0\le t\le\tau$ with $2\tau R<1$. Every such separation stays
at least $(1-2\tau R)r$. Taylor's formula costs at most

$$
 \frac{\tau^2}{(1-2\tau R)^3}
 \sum_{i<j,\lambda}\frac{|B_i-B_j|^2}{|x_i-x_j+\lambda|^3}
 \le \frac{2\tau^2}{(1-2\tau R)^3}\sum_i A_i|B_i|^2
$$

beyond the linear term. Combining this with $V(X-\tau B)\ge Nw_*$ yields, with bars
denoting label averages,

$$
 \kappa\,\overline{Q|B|^2}\le D,\qquad
 \overline{|B|^2}\le\frac D{\kappa H},\qquad
 \overline{z^2}\le\frac D{\kappa R^2 H^{1/3}},\qquad
 \kappa=\tau-\frac{2\tau^2}{(1-2\tau R)^3}>0. \tag{F3}
$$

We only choose parameters with this last positivity. For $R=1,\tau=1/10$ it gives
$39/640$.

## 2. Divergence and collisions

Suppressing the label, the diagonal derivative matrix almost everywhere is

$$
 \nabla_i B_i=\frac{\sqrt{1-z^2}}{Q}(I-vv^T)M
 -\frac{R}{3Q^{4/3}}(3-2z^2)v(\nabla_i Q)^T .
$$

Use $\nabla_iQ={\bf1}_{A_i>H}\nabla_i A_i$ almost everywhere by the Lipschitz
chain rule. The matrix norm is at most $2+3R$. The field is periodic, globally
bounded and extends by zero when the tagged label coincides with another, since
$|B_i|\le Rr$. When two other labels coincide, the sums defining $g_i,A_i$ are smooth
in $x_i$ away from them. For fixed other positions remove disks of radius $h$ about
the finitely many poles in the tagged torus. The boundary term against a smooth
test is $O_N(h)$ by boundedness and vanishes. This proves the stated diagonal weak
derivatives by Fubini without any singular measure at collisions. No uniform bound
on the number of near neighbors is assumed.

Taking the trace, $v^TMv\le 2A_i z^2$. For $0\le z\le1$,

$$
 1-(1-2z^2)\sqrt{1-z^2}
 =z^2\big[1/(1+\sqrt{1-z^2})+2\sqrt{1-z^2}\big]\le(5/2)z^2.
$$

It follows that

$$
 \operatorname{div}_i B_i\ge A_i/Q_i-(5/2)z_i^2-3Rz_i{\bf1}_{A_i>H}. \tag{F4}
$$

For $\mathcal D=\mathbb E D$ and $K=N^{-1}\sum\|\nabla_i\Psi\|_2^2$, integration
by parts and (F3) give

$$
 \mathbb E\,\overline{\operatorname{div}_i B_i}
 \le 2\sqrt{\mathcal D K/(\kappa H)} . \tag{F5}
$$

Bounded $B$ and diagonal divergences permit approximation of $H^1$ wave functions
by smooth ones in the integration identity before applying (F3). Spin sums and
mixtures use the same Cauchy–Schwarz inequality.

**Without comparison.** Set $w_*$ to the cell's own classical infimum.
For $d>2$ the sites with no other label closer than 2 have disjoint open unit disks
on the torus, so at most a fraction $1/\pi$ can be such sites. With $H=1/8$,
$R=1,\tau=1/10$, (F3)–(F5), $z^2\le z$ and $A_i\ge1/8$ on the remaining sites give

$$
 1-1/\pi\le(11/2)\sqrt{2\mathcal D/\kappa}
       +2\sqrt{8\mathcal D K/\kappa}.
$$

Thus either $\mathcal D$ is bounded below by a positive constant or
$\mathcal D K$ is. This already forces a correction of order at least
$\ell^{-1/2}$ in scaled units for $\ell\ge1$, relative to that infimum.

## 3. A uniform constant from thinning

Now use $w_*=w_A$ and $d>3a$. Set $S=\sum_{0\ne\lambda\in\Lambda}|\lambda|^{-3}$.
The nonzero periods of length at most $r\ge d$ number at most
$(1+2r/d)^2-1$ by packing disks of radius $d/2$ including the origin. Integrating
this bound against $3r^{-4}dr$ gives $S\le18/d^3<0.55$. Also $8.5<T<9$.
For the latter, sum the first 24 triangular shells $j=\max(|m|,|n|,|m+n|)$ using
$r^2=a^2(m^2+mn+n^2)$. The omitted sum is at most
$6(\sqrt3 a/2)^{-3}\sum_{j>24}j^{-2}<8/24$. The accompanying
[quantum_check.py](quantum_check.py) verifies the bounds by integer and rational arithmetic.

Let $x$ be the fraction with $A_i>H$ and retain only the other labels.
Their periodic lift has density $p=1-x$. If $p>0$, rescale coordinates by $\sqrt p$
to unit density, and integrate the nonnegative Gaussian discrepancies (1)
against $t^{1/2}dt/[a^3\Gamma(3/2)]$. Both positive off-origin sums converge
separately here because exponent 3 exceeds the dimension. This gives a mean
inverse-cube sum over retained sites of at least $p^{3/2}T$ in the original
coordinates, counting own images. Dropping own images costs exactly $S$ per
retained site. Restoring the removed neighbors can only increase the sums. Hence

$$
 \overline{\min(A_i,H)}\ge p^{5/2}T-pS+xH
 \ge T-S+x(H-5T/2).
$$

This also holds for $p=0$ by the first inequality and convexity of $p^{5/2}$.
At $H=36$, $R=1$, this says $\overline{A_i/Q_i}\ge11/50+(3/8)x$.
Pointwise $3z\le3/8+6z^2$, so the $x$ term pays for the linear error in (F4).
The resulting mean divergence is at least
$11/50-(17/2)\overline{z^2}\ge11/50-43D$, using (F3). Thus

$$
 11/50\le 43\mathcal D+2\sqrt{\mathcal D K/(36\kappa)} .
$$

The right side is a quadratic form on $(\sqrt{\mathcal D},\sqrt{K/(2\ell)})$.
Its largest eigenvalue is the denominator of (F1), and the squared vector norm is
$\delta$. For $\sqrt{r_s}\ge25$ the denominator divided by $\sqrt{r_s}$ is at most
$43/50+\sqrt{(43/50)^2+2\sqrt\pi/(36\kappa)}<22/9$. This proves (F1).
The same inequality forces $\mathcal D K$ bounded away from zero once
$\mathcal D\to0$. If $\delta=O(\ell^{-1/2})$, both nonnegative parts of $\delta$
must therefore separately have order $\ell^{-1/2}$.

## 4. A stronger asymptotic constant from Gaussian rows

It suffices to consider sequences on which $\sqrt\ell\,\delta$ stays bounded.
Then $\mathcal D\to0$. In the notation of (1)–(3), take the two subsets with
$y_i(t)-m(t)$ of either sign. Since
$\sum_i(1+y_i)=N(1+m)+L$, (3) gives

$$
 \overline{|y_i-m|}\le 2L/N+2\sqrt{(L/N)(1+m+L/N)} .
$$

On any fixed compact interval $J\subset(0,\infty)$, integrating the expectation
of this inequality against $t^{1/2}dt$ gives $O_J(\mathcal D+\sqrt{\mathcal D})$
by (2), bounded $m$ and Cauchy–Schwarz. Put
$T_J=\int_J m(t)t^{1/2}dt/[a^3\Gamma(3/2)]$.
The corresponding truncated integral of $y_i$ is at most $A_i+S$, including
own images. Since $T_J\le T$, clipping at $H=T$ gives

$$
 \mathbb E\,\overline{\min(A_i,T)}
 \ge T_J-S-O_J(\mathcal D+\sqrt{\mathcal D}).
$$

First take the sequence limit inferior ($S\to0$), then exhaust $(0,\infty)$ by
compact intervals. Thus $\mathbb E\,\overline{A_i/Q_i}\to1$ at $H=T$.
For any fixed admissible $R,\tau$, the other errors in (F4) vanish in expectation
by (F3). Equations (F4)–(F5) give $\liminf\mathcal D K\ge\kappa T/4$.
Now $\sqrt\ell\,\delta\ge\sqrt{2\mathcal D K}$. With $\tau=1/4$ let $R\downarrow0$
**after** the sequence limit so that $\kappa\to1/8$. This proves (F2).
No identification of a limiting energy, phonon spectrum, or global order is used.
