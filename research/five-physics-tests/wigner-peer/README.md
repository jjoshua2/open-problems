# Independent review of the planar Coulomb relocation argument

This review addresses claim [X-wigner-repair](../../../claims/X-wigner-repair.md) and the proposed argument on pages 3–4 of the physics notes. The input index revision was e79ab95bf56b428bcf84aa237e029fc67bc4adaa. No energy scorer was used.

**Result.** For a unit-density periodic planar Coulomb gas, a charge at distance at most $R=1/\sqrt{2\pi}$ from another can be moved to save at least $1/600$ in total scaled energy for $N\ge100$. Every minimizing destination avoids all such pairs. This is a deterministic lemma using standard fractional Laplacian identities. The original three cases work. I use different cutoffs to give explicit constants.

**Conditional consequence.** Assume the separated-configuration estimate of Muratov and Simon, Theorem 2.9(i), at separation $R$, with constant $c_{\rm MS}>0$, and their lower bound in Theorem 2.4(i). Then for every sufficiently large rectangular box of fixed aspect ratio, the number of defective cells in any distinct configuration satisfies

$$
 B\le \max\{15600,c_{\rm MS}^{-1}\}\,N(w-w_\triangle).
$$

This controls the same good-cell event as the assumed estimate, including the foot of each perpendicular. I checked the announcement and the match of conventions. I have not independently proved the calibration or verified its computer-assisted inequalities. The numerical constant $c_{\rm MS}$ is unspecified here.

The [calibration supplement](compactness.md) gives a stronger conditional version for **every fixed positive tolerance**. It bypasses the unspecified separation in Theorem 2.9 using the announced scalar calibration and its exact large-radius continuation.

## 1. Scope of the external input

[Muratov and Simon, arXiv:2612.00414v1](https://arxiv.org/pdf/2612.00414v1) define $w$ by (2.2)–(2.4), including the regular self term, and total excess $E=N(w-w_\triangle)$ by (2.9). Theorem 2.4(i) concerns all distinct configurations on the indicated rectangular tori. Theorem 2.9(i) requires sufficiently large $N$ and pair separation $2d_0$. It gives at most $E/c_{\rm MS}$ exceptions. Each remaining cell is hexagonal, with each generator-to-line distance within $\delta_0<d_\triangle/10$ of $d_\triangle=12^{-1/4}$, each perpendicular foot on the edge, and consecutive normal gaps within $\alpha_0<\pi/30$ of $\pi/3$.

Theorem 2.9 itself names an existential $d_0$. Proposition 3.9 gives $d_0=1/\sqrt{8\pi}$ for minimizers, and Proposition 3.10 uses $d\ge d_0$ for the calibration. The assumption here explicitly uses Theorem 2.9(i) with $2d_0=R$. Proposition 3.9 alone cannot supply that estimate on arbitrary separated configurations. The introduction, p. 4, defers proof details to a forthcoming paper. No assertion about the independent validity of those deferred details is needed for Sections 2–4.

## 2. Exact electrostatics and the disk identity

Let $G$ be the planar trace of the periodic kernel with one source and background $-1/N$ on a torus of area $N$. Using angular wave vectors $k$, the three-dimensional equation (1.4) gives the Fourier coefficient $2\pi e^{-|k||z|}/(N|k|)$ for $k\ne0$, with zero constant mode. At the plane the kernel is $1/|x|$ plus a continuous remainder near the source. Freeze $N-1$ charges and set

$$
 V(x)=\sum_{j\ {\rm frozen}}G(x-a_j),\qquad
 u(x)=V(x)-\min V,\qquad \rho=(N-1)/N .
$$

The minimum exists on the compact torus away from poles because $V$ tends to positive infinity there. The self term is location-independent. The two occurrences of each moving pair cancel the energy factor $1/2$, so relocation to a minimizer lowers $Nw$ by exactly $u(x)$. The Fourier formula also gives $|D|u=2\pi(\sum\delta-\rho)$ with $|D|=\sqrt{-\Delta}$ and the sum over all lifted frozen charges. One can verify this on smooth periodic mollifications termwise, with $|D|$ on $\mathbb R^2$ acting on plane waves via the same multiplier.

Put a pole at zero. Rescale once more for this proof only, taking $F(x)=R u(Rx)$ and writing $p$ for the rescaled poles. Then

$$
 F\ge0,\qquad |D|F=2\pi\sum_p\delta_p-\rho.
$$

Let $K=2/\pi$, $r=|x|<t$, $D_t=\sqrt{t^2-r^2}$. Away from the poles,

$$
\begin{aligned}
 F(x)&=K\left[\frac{\arccos(r/t)}r-\rho D_t\right]+A_t(x)+H_t(x),\\
 A_t(x)&=\sum_{0<|p|<t}\frac{K}{|x-p|}
 \arctan\left(\frac{D_t\sqrt{t^2-|p|^2}}{t|x-p|}\right),\\
 H_t(x)&=\int_{|y|>t}
 \frac{D_t F(y)}{\pi^2\sqrt{|y|^2-t^2}\,|x-y|^2}\,dy .
\end{aligned}
$$

Use equality for pole-free boundaries. The lower bound by the same right side suffices for a boundary containing a pole.

Here are the normalization and limiting checks.

- [Bucur, arXiv:1502.06468](https://arxiv.org/pdf/1502.06468), equations (1.14), (1.17)–(1.18), (1.22), Theorems 2.10 and 3.1–3.3, gives Poisson constant $1/\pi^2$ and Green constant $1/(2\pi^2)$ for dimension two and fractional exponent $1/2$. Integrating $v^{-1/2}/(1+v)$ gives $2\arctan\sqrt v$. Each point source has weight $2\pi$. The central pole gives $\arctan(D_t/r)=\arccos(r/t)$.
- [Dyda, arXiv:1103.3387](https://arxiv.org/pdf/1103.3387), Theorem 1, equation (5), with $d=2$, $\alpha=1$, $p=1/2$, gives $|D|\sqrt{(t^2-|x|^2)_+}=\pi/2$ inside. Dyda uses the opposite sign for his generator. Equivalently use Bucur, Lemma 3.4 and Theorem 3.5. Before the second rescaling the background term is $-4\rho\sqrt{s^2-|x|^2}$.
- Convolve the periodic lift with a smooth nonnegative approximate identity of compact support. Each mollified function is bounded and smooth, with smooth sources. Superposition and uniqueness in the two disk problems give the formula for it. Interior pole integrals converge by continuity of the Green kernel at the pole for fixed $x\ne p$. The constant background is unchanged. For the exterior integral with a pole-free boundary, use uniform convergence on a thin collar and the integrable inverse square-root singularity there. Off the collar the weight is bounded on compact sets and $O(|y|^{-3})$ at infinity. Convergence in $L^1$ on each periodic cell thus gives convergence of the weighted integral by summing over cells. The lift is locally integrable because the pole is $1/|x|$ in two dimensions. At a boundary pole drop its nonnegative mollified contribution and use Fatou's lemma for the exterior. This proves the lower bound without choosing a radius by perturbation.

## 3. Uniform saving at the closed threshold

Throughout $N\ge100$, so $.99\le\rho<1$. At $t=1$, the inequality $\arccos v\ge\sqrt{1-v^2}$ gives

$$
 F(x)\ge K\sqrt{1-r^2}\,(1/r-1).
$$

This deals with $0<r\le.97$, giving $F/R>1/600$. At any pole $p$, the same identity and $\arccos v\ge(\pi/2)(1-v)$ by concavity give the additional estimate

$$
 F(y)\ge 1/v-1-K\ge 1/v-1.637,\qquad v=|y-p|\in(0,1).
$$

Consider $.97<r\le1$, put $s=1.005$ and $D=D_s$. The first bracket in the disk formula, including its coefficient, is bounded below by $K D(1/(sr)-\rho)\ge-.005 K D$. We prove $(A_s+H_s)/D>.01$.

**Near pole.** If another pole satisfies $0<|p|\le1$, write $b=\sqrt{s^2-|p|^2}/s>.099$ and $d=|x-p|\le2$. Since $\arctan v\ge v/(1+v)$ on $v\ge0$, its contribution divided by $D$ is at least

$$
 \frac{K b}{d(d+Db)}\ge \frac{.099 K}{2(2+s)}>.01 .
$$

**Intermediate pole.** If $1<|p|\le1.2$, integrate over the outward half annulus $.101\le v\le.6$ with $(y-p)\cdot p\ge0$. Then $|y|^2\ge1+.101^2>s^2$. If $1.2<|p|\le1.6$, use the entire disk $0<v\le.19$, where $|y|>1.01$. In these two cases let $(q,l,h,m)$ be $(1.2,.101,.6,1)$ and $(1.6,0,.19,2)$ respectively. We have $|y|\le q+v$ and $|x-y|\le1+q+v$. Set

$$
 f(z)=\frac1{\sqrt{z^2-1}(z+1)^2},\quad
 W(v)=1-1.637v,\quad I=\int_l^h W(v)\,dv,\quad J=\int_l^h vW(v)\,dv.
$$

The weight is positive and $f$ is convex for $z>1$ since $f(z)=(z-1)^{-1/2}(z+1)^{-5/2}$ is log-convex. The lower bound centered at $p$, polar integration and Jensen give

$$
 \frac{H_s}{D}\ge\frac m\pi\int_l^h W(v) f(q+v)\,dv
 \ge \frac{mI}{\pi} f(q+J/I)>.01.
$$

The two lower bounds exceed $.01027$ and $.01037$ respectively.

**Isolated pole.** Suppose there is no other pole within $1.6$. Evaluate at $e=x/r$ with radii $a=1.5\le t\le b=1.6$. There are no other interior poles. The central expression $\arccos(1/t)-\rho\sqrt{t^2-1}$ has derivative $(1/t-\rho t)/\sqrt{t^2-1}<0$. Nonnegativity of $F(e)$ and the exact disk formula imply

$$
 H_t(e)\ge K\left(.99\sqrt{a^2-1}-\arccos(1/a)\right)=:M .
$$

To transfer this to the small disk, fix $q=|y|\ge a$. We have $|x-y|/|e-y|\le1+.03/(a-1)=1.06$. The ratio of the radius-averaged large Poisson kernel to the kernel of $H_s(x)/D$ is bounded above by

$$
 \frac{1.06^2 b}{b-a}\,q\int_a^{\min(b,q)}
     \frac{dt}{\sqrt{q^2-t^2}}
 \le 1.06^2\,2b\sqrt{\frac b{b-a}}=:C .
$$

Indeed, for $a\le q\le b$, replace $q+t$ by $q$ in the square root, giving an upper bound $2\sqrt{q(q-a)}$ for the integral times $q$. For $q\ge b$, the integrand multiplied by $q$ decreases as $q$ increases. Outside the integration region the large kernel is zero. All integrands are nonnegative, so Tonelli gives $H_s(x)/D\ge M/C>.0117$. This step uses the lower bound on the averaged exterior integral.

Since $D\ge\sqrt{s^2-1}>.1$, the conclusion at the original unit density is

$$
 u(Rx)=F(x)/R \ge \frac{.1}{R}(.01-.005K)>.001708>\frac1{600}.
$$

The original proposal's separate numerical assertion also passes. At $\rho\ge3/4$ and physical observation radius $R$, the central terms for disk radii $2R$ through $2.5R$ are at most $-(K/R)(3\sqrt3/4-\pi/3)<-.4017$. The explicit proof above uses $N\ge100$ to tighten the constants.

## 4. Restoring the original diagram

Whenever a pair has torus distance $\le R$, move one member to a minimizing destination of its frozen potential. A destination has $u=0$, hence distance strictly greater than $R$ from all frozen points. No new close pair is created. Every moved label stays isolated under subsequent moves, so the process terminates in at most $N$ moves. For $m$ moves and final excess $E'$,

$$
 E\ge E'+m/600 .
$$

This deterministic inequality does not yet require a crystalline energy floor.

Mark cells good in the repaired lifted diagram according to the event in Section 1. Write $d=d_\triangle$. Each good cell contains the open disk of radius $.9d$ centered at its generator and is contained in the closed disk of radius $L=1.1d/\cos(33^\circ)$. Indeed every ray is within $33^\circ$ of some facet normal and meets that supporting line by radius $L$. The open disks of good centers are disjoint.

Compare the complete repaired diagram with the original one. The following two counts include all good repaired labels whose status could change.

- For each **repaired** location of a moved label, count good centers within $2.2d$. This includes the moved label itself when good. For an unmoved center, removing the location could matter only if a removed generator supplied a facet, at distance twice the facet support distance. Keeping all facets suffices to specify the entire convex polygon, including in the presence of redundant vertex ties.
- For each **original** location of a moved label, count good centers within $2L$. An added generator farther than $2L$ cannot cut a point of the repaired cell by the triangle inequality. No separation of the original moved locations is assumed.

Apply these tests simultaneously. A good center missed by both tests retains every facet constraint and acquires no cutting constraint. The argument uses the lift, so one may fix a single image of each tested location and count all nearby images of good centers. A disk of radius $b$ contains at most $(1+b/(.9d))^2$ such centers by disjoint area comparison. For $b=2.2d$ and $2L$ this gives integer bounds 11 and 15. Thus $B\le B'+26m$ for the two bad counts. For shortest period $>4.4d$, the six neighboring facet generators of a good lifted cell have distinct torus labels, different from the center.

## 5. Conditional transfer to quantum samples

Now invoke the two assumptions from Section 1. We have $E'\ge0$ and $B'\le E'/c_{\rm MS}$. Therefore

$$
 B\le E'/c_{\rm MS}+15600(E-E')
   \le \max\{c_{\rm MS}^{-1},15600\}E .
$$

The estimate is pointwise in the original sample. Averaging it requires no measurable choice of a repair. It applies to equilateral period vectors $v,w$ at $60^\circ$ by passing to the rectangular sublattice generated by $v,2w-v$. This doubles area and particle number at fixed density. Both the lifted sources and the decaying potential are unchanged by uniqueness, including the regular self term. Consequently $E$ and $B$ both double. No symmetry constraint on individual repairs in the doubled box is needed.

For an independent trial bound take physical Hartree kinetic energy $-\Delta/2$ and scale lengths by $\ell=\sqrt\pi r_s$. Multiply physical energies by $\ell$, obtaining kinetic operator $-\Delta/(2\ell)$ and scaled potential $Nw$. A configuration-independent energy offset can be subtracted from both the target and the trial. Assume a compatible triangular torus and a fixed spin population with no further restriction excluding localized determinants. For $r_s\ge625$, choose one disjoint orbital per site, using

$$
 h=\tfrac12 r_s^{-1/4}\le .1,\qquad
 f_h(x)=h^{-1}f(x/h),\qquad
 f(x)=\sqrt{3/\pi}\,(1-|x|^2)_+ .
$$

Direct integration gives $\int|f|^2=1$, $\int|\nabla f|^2=6$, $\int |x|^2 |f|^2=1/4$. The scaled kinetic energy per particle is $3/(\ell h^2)=12/(\sqrt{\pi r_s})$. Disjoint supports imply that symmetric position observables have the product-displacement law up to label permutations. For two different sites the difference $\xi$ of independent displacements satisfies $\mathbb E\xi=0$, $\mathbb E|\xi|^2=h^2/2$ and $|\xi|\le2h$.

Away from poles the periodic Hessian is the absolutely convergent image sum of the Hessian of $1/|x|$. To see this, first use height $z>0$, where the planar Hessian of $(|x|^2+z^2)^{-1/2}$ is integrable, with zero integral by the boundary flux at infinity. Periodize the Hessian. Its nonzero Fourier coefficients agree with those from Section 2 by two planar derivatives of the full-plane kernel, whose transform solves the same vertical mode equation. Let $z\downarrow0$ locally away from poles using the summable $O(|p|^{-3})$ tail and distributional convergence of the trace.

The interaction Hessian has norm $2/|p|^3$ for a single image. The triangular nearest distance exceeds one, so along every displacement segment the distance from the image stays at least $.8|p|$. Taylor's formula, zero mean, the second moment and the pair factor $1/2$ bound the expected excess potential per point by

$$
 \frac{h^2}{4(.8)^3}\,S,\qquad
 S=\sum_{p\in\triangle\setminus\{0\}} |p|^{-3}
 \le \pi^2(2/\sqrt3)^3 <16 .
$$

Here the shell of triangular coordinates $(j,k)$ with $\max(|j|,|k|,|j+k|)=m$ has $6m$ sites and radius at least $\sqrt3 m/2$. Including images of the same site only enlarges this positive bound. The scaled trial energy per particle is at most $w_\triangle+9/\sqrt{r_s}$ since $12/\sqrt\pi+16/(16(.8)^3)<9$.

For any normalized state within $\eta$ per particle of the scaled ground energy in that sector, kinetic positivity and the trial give $\mathbb E E/N\le9/\sqrt{r_s}+\eta$. Distinct samples occur almost surely for a position density. For a uniform random label, conditionally on the external estimates,

$$
 \mathbb P(\mathrm{bad})\le
 \min\!\left\{1,\max(15600,c_{\rm MS}^{-1})(9/\sqrt{r_s}+\eta)\right\}.
$$

One can take the thermodynamic limsup at fixed $r_s$ followed by the dilute limit with scaled error tending to zero. This provides a fixed-tolerance local statement. It gives no common crystal orientation, transition density, or claim about a finite incompatible box's quantum phase.

## 6. Reproduction

Run `python3 check.py` in this directory with Python 3.8 or later. Only standard-library rational arithmetic enters the comparisons. Decimal output is for readability. The script checks the draft's large-disk margin, the near, intermediate and isolated cases, conversion back to total energy, packing counts and the trial coefficient. It brackets $\pi$ by alternating arctangent sums and checks $\arccos(2/3)<.842$ via the alternating cosine series. It does not check the external calibration.
