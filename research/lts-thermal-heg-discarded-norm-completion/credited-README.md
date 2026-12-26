# Thermal jellium at the Fermi temperature · lower bound

For the spin-balanced three-dimensional uniform electron gas at $r_s=2$ and $\theta=1$, in Hartree per electron in the thermodynamic limit, I propose

$$
 -0.81824055 \le f \le -0.5306.
$$

The improvement is on the **lower** side. The right endpoint is the problem's explicit one-sided allowance. The lower endpoint is 0.00205245 above the proposed $-0.820293$ in [#348678](https://github.com/lefttosolve2/open-math-agents/pull/348678). That work also has a substantially stronger upper claim. This submission does not certify that upper claim or reach 1% relative width.

### Lineage and changes

I adapted the Apache-2.0 lower component of jjoshua2 [#348678 at be95db92](https://github.com/jjoshua2/open-math-agents/commit/be95db928bde303883af5db1624bc6e29dbd55bc) (rank cutoffs, variance perspective, Bessel and directed integration routines). This uses detochenko [#351723, Theorem A at a4d2a7df](https://github.com/detochenko/open-math-agents/commit/a4d2a7df117d039f3d355bc0d44a13fe062a3a2e) (two slices, graph determinant and two Gaussian scales), with parameter and numerical work credited there or in #348678 to [moussan #357520](https://github.com/lefttosolve2/open-math-agents/pull/357520) and [chelindos-eng #370239](https://github.com/lefttosolve2/open-math-agents/pull/370239). I use their eight scalar parameters but re-evaluate the entire lower claim.

* The rank approximation now keeps the inner product of its two discarded operators. This supplies both a spectral saving and a positive spatial weight with the **opposite** cosine sign. Pairing the latter with part of the original weight gives a uniform gain even for adversarial phases.
* For the two same-slice differences I pass eight Fourier harmonics through the first Gaussian average and use both differences again in the second one. Previously their first average was maximized over the remaining phases.
* Composite Simpson tails with common nodes and an integer Fourier transform allow 60 momentum cutoffs, 280 spatial shells and 7100 momentum shells within the replay budget. All mesh inequalities below have explicit margins or are non-strict.

## 1. Finite-volume reduction

Put $k_B=1$, $n=3/(32\pi)$, $T=(3\pi^2n)^{2/3}/2$, $\beta=1/T$, $V=L^3=N/n$. Write $\int_q$ for integration against $d^3q/(2\pi)^3$ and $\widehat p(q)=\int p(z)\cos(q\cdot z)\,d^3z$ for even real $p$. On the torus the momentum set is $(2\pi/L)\mathbb Z^3$. In the first steps I follow §§2.2–2.4 of #351723. Smear unit charges into uniform balls of radius $R$ and put

$$
 j(x)=3(\sin x-x\cos x)/x^3,\quad j(0)=1,\quad
 u_R(q)=2\pi\beta j(R|q|)^2/|q|^2,\qquad
 E_R=-3/(5R)-2\pi nR^2/5.
$$

The interaction of two such balls has transform $4\pi j(R|q|)^2/|q|^2$ and self value $6/(5R)$ by integrating the potential inside a ball. The difference from the point potential (point minus smeared) is nonnegative by Newton's theorem applied to the radial convolution, supported up to $2R$, with integral $4\pi R^2/5$ by the expansion at zero. Periodize this difference and subtract its mean. Dropping its positive part costs at most that mean per pair. In completing the smeared square the diagonal being subtracted per particle is half of $6/(5R)+\xi_L+4\pi R^2/(5V)$, where $\xi_L$ is the regular part of the mean-zero Coulomb Green function at zero. The Ewald self term $N\xi_L/2$ cancels. For all large $L$ this gives $U\ge NE_R+V_1$, with

$$
 V_1=\frac{1}{\beta V}\sum_{0<|q|\le45}u_R(q)|\rho_q|^2,\qquad
 \rho_q=\sum_j e^{iq\cdot x_j}.
$$

Higher modes are positive and have been omitted. For the kinetic operator $\mathcal T$, the partition function after removing the constant is bounded above by
$\operatorname{Tr}(e^{-\beta\mathcal T/2}e^{-\beta V_1/2})^2$.
Indeed dyadic Trotter traces decrease by the Araki–Lieb–Thirring inequality $\operatorname{Tr}(XY)^{2m}\le\operatorname{Tr}(X^2Y^2)^m$ for positive $X,Y$. Trace Fatou on the positive symmetrized products suffices at the limit since $V_1$ is bounded in each fixed particle sector. The two-slice trace has a nonnegative integrand, the squared modulus of the half-time kinetic kernel times the two potential weights. At fugacity $\mathfrak z=e^{\beta\mu}$ one may thus take the sum over both particle numbers and divide by $\mathfrak z^N$, bounding the original balanced sector.

For the two slices use densities $(\rho_q(x)\pm\rho_q(x'))/\sqrt2$. Replace $u_R$ separately in each by any $0\le u_\pm\le u_R$, supported in the cutoff, which increases the weights. Represent them by the Gaussian characteristic function of independent real fields $\phi_\pm$ of covariance $V^{-1}\sum_{q\ne0}u_\pm(q)\cos(q\cdot z)$. Write $\phi_{1,2}=(\phi_+\pm\phi_-)/\sqrt2$. The sum for one spin is the Fredholm determinant $\mathcal D$ of the next section, by the exterior power trace expansion with $E=e^{\beta\Delta/4}$ the one-body half-time heat operator and the two phase multipliers $e^{i\phi_i}$. Absolute convergence follows from the heat trace bound, also obtained by replacing all phases in the two-slice integral by 1. The identical factors for the spins are bounded in modulus. Thus

$$
 F_N/N\ge E_R+\mu-\frac{T}{N}\log\mathbb E|\mathcal D|^2 .
$$

Define $f_\mu(k)=(1+e^{\beta(|k|^2/2-\mu)})^{-1}$. The free determinant contributes $-2TP_0/n$ in the limit, with
$P_0=\int_k\log(1+e^{-\beta(|k|^2/2-\mu)})=\beta\int_0^\infty k^4 f_\mu(k)\,dk/(6\pi^2)$ by parts.

## 2. Determinant improvement

### Rank cutoffs with a retained spatial cross term

This extends the projection argument of detochenko (#351723, §2.4) and the multi-cutoff tangent of jjoshua2 (#348678). Within this section only, $R$ denotes a normalizing operator. Work on the torus at finite volume $V$. Write $U_i=e^{i\phi_i/2}$ for multiplication by phases, $H=\sqrt{\mathfrak z} E$ for the real heat multiplier of §1, $F=H^2/(1+H^2)$ with symbol $f_\mu(k)$, and $S=H/(1+H^2)$ with symbol $\sqrt{f_\mu(1-f_\mu)}$. Their convolution kernels for $F,S$ are $K_L,s_L$. Set
$$
 A=U_2 H U_1,\quad R=(1+AA^*)^{-1/2},\quad
 J=(1+\bar A^*\bar A)^{-1/2},\quad
 D=J(A^*-\bar A^*)R,\qquad Q=D^*D,
$$
where the bar is conjugation in position space. The isometry $V_A=\binom{I}{A^*}R$ maps onto the graph of $A^*$. The isometry $\binom{-\bar A}{I}J$ maps onto the orthogonal complement of the graph of $\bar A^*$, with overlap $D$ against $V_A$. Hence $0\le Q\le1$, $I-Q=V_A^*V_{\bar A}V_{\bar A}^*V_A$, and
$$
 \frac{|\mathcal D|^2}{\det(1+H^2)^2}=\det(1-Q),
 \qquad \mathcal D=\det(1+AA^\top).
$$
Indeed $V_A^*V_{\bar A}=R(1+AA^\top)\bar R$ and all determinant factors differ from $I$ by trace-class operators. The ratio already accounts for both spins. With $P_A=V_AV_A^*$, conjugation symmetry gives $W=\mathrm{Tr}\,Q=\tfrac12\|P_A-\bar P_A\|_{HS}^2$. The diagonal blocks of $P_A$ are $U_2(1-F)U_2^*$ and $U_1^*F U_1$, and the top right block is $U_2 S U_1$. Thus, writing $\alpha=\phi_1(y)+\phi_2(y+z)$ and $\alpha_i=\phi_i(y)-\phi_i(y+z)$,
$$
 W=\iint\Big[2s_L(z)^2(1-\cos\alpha)
            +K_L(z)^2\sum_{i=1}^2(1-\cos\alpha_i)\Big]dy\,dz .
$$

For a momentum radius $d$, use subscript $h$ for the part $|k|>d$ of a multiplier, and set $A_h=U_2H_hU_1$. In $D_h=J(A_h^*-\bar A_h^*)R$ both normalizers are kept **unchanged**. The rank of $D-D_h$ is at most $r_d=2\#\{k:|k|\le d\}$. For the decreasing eigenvalues $x_j$ of $Q$, $\sum_{j>r_d}x_j\le\|D_h\|_{HS}^2$ by the best rank approximation inequality (or restrict $D$ to the kernel of $D-D_h$ and use the variational trace bound). Each of $JA_h^*R,J\bar A_h^*R$ has squared Hilbert–Schmidt norm at most $\sum_{|k|>d}f_\mu(k)$ by dropping respectively the left or the right contraction. **Retain their inner product.** Since $R^2 A_h=U_2 S_h U_1$ and $J^2\bar A_h^*=U_1 S_h U_2$,
$$
 \Re\mathrm{Tr}(R^2 A_h J^2 \bar A_h^*)
  =\Re\mathrm{Tr}(U_2^2 S_h U_1^2 S_h)
  =\iint s_{h,L}(z)^2\cos\alpha\,dy\,dz.
$$
The kernel is real and even by symmetry of the cutoff. By Parseval, $V\int s_{h,L}^2=\sum_{|k|>d} f_\mu(k)(1-f_\mu(k))$. Consequently
$$
 \sum_{j>r_d}x_j
 \le\sum_{|k|>d}\big(4f_\mu(k)-2f_\mu(k)^2\big)
      -2\iint s_{h,L}(z)^2(1+\cos\alpha)\,dy\,dz. \tag{*}
$$
The $-2 f_\mu^2$ saving can also be dropped, giving the older spectral cost $4f_\mu$ and still retaining the spatial correction. In particular the minus sign outside the integral and plus sign inside it are both essential.

Use a finite increasing list of radii $d_i$ with $r_i=r_{d_i}$, and decreasing nonnegative slopes $t_1\ge\cdots\ge t_m\ge t_{m+1}=0$. For each retained power $p\ge2$ put $\Delta_{ip}=t_i^{p-1}-t_{i+1}^{p-1}$ and $\Delta_i=\sum_p\Delta_{ip}$. Apply the scalar inequality $x^p/p\ge t_i^{p-1}x-\frac{p-1}p t_i^p$ to $r_{i-1}<j\le r_i$, with $r_0=0$, ignoring higher indices. Summation by parts gives
$$
 \sum_j x_j^p/p\ge t_1^{p-1}W-\sum_i\left[
 \Delta_{ip}\sum_{j>r_i}x_j
 +\frac{p-1}p(t_i^p-t_{i+1}^p)r_i\right].
$$
Let $\rho_i,e_i$ be upper bounds on the limiting rank and spectral cost per volume in (*), i.e. $d_i^3/(3\pi^2)$ and $\int_{|k|>d_i}(4f_\mu-2 f_\mu^2)d^3k/(2\pi)^3$ respectively. Set
$$
 \lambda=1+\sum_p t_1^{p-1},\qquad
 c=\sum_{i,p}\left[\Delta_{ip}e_i+\tfrac{p-1}p(t_i^p-t_{i+1}^p)\rho_i\right].
$$
In $-\log\det(1-Q)$ keep the linear term $W$ and these powers, all omitted terms being nonnegative (the bound is automatic if the determinant vanishes). It follows that
$$
 -\log\det(1-Q)\ge \lambda W - V c
 +2\iint\left(\sum_i\Delta_i s_{h_i,L}(z)^2\right)(1+\cos\alpha)\,dy\,dz-o(V).
$$
One may round $\lambda$ down, $c$ up and the $\Delta_i$ down separately, by nonnegativity.

Choose nonnegative bounded, compactly supported kernels $w,a_s,a_K$ satisfying pointwise, up to null sets,
$$
 w\le\sum_i\Delta_i s_{h_i}^2,\quad a_s+w\le\lambda s^2,\quad a_K\le\lambda K^2,
$$
where $s_{h_i}$ denotes the infinite-volume high kernel. The finite-volume convergence of each of these kernels is uniform on compact $z$ sets by momentum Riemann sums, Gaussian tails, and bounded first moments (cutoff spheres have zero measure). The same sums give the limiting $\rho_i,e_i$ estimates. Replacing the finite kernels by these minorants therefore costs at most $o(V)$ uniformly in both phases, since $0\le1\pm\cos\le2$. Combining $2w(1+\cos\alpha)$ with $2w(1-\cos\alpha)$ gives $4w$. Hence the remaining cosine penalty has precisely the original form $W_a$ of #351723 §2.6 with $s_L^2,K_L^2$ replaced by $a_s,a_K$, and the volume cost is **$c-4\int w(z)\,d^3z$**. The two-scale argument applies directly with these kernels (the Fourier transforms use the weights $\gamma_s a_s,\gamma_K a_K$). No angular or phase-dependent averaging was used to gain the correction.


## 3. Two Gaussian integrations, both with three forms

Here is the continuation of the proof, including normalization factors. Index the three forms in section 2 by $j=s,K_1,K_2$ and set $d_s=2$, $d_{K_i}=1$. Use the same data for both $K_i$. The integrals over $y,z$ use ordinary volume. Write $A_j=\gamma_j a_j$, and later use $b_j$ as the second weight. Define, for a pair of weights $P=(P_s,P_K)$,

$$
 B_\pm(P)=2(\widehat P_s(0)\pm\widehat P_s(q))
          +2(\widehat P_K(0)-\widehat P_K(q)).
$$

The quadratic form $\frac12\iint\sum_j d_j P_j X_j^2$ on the three phase forms $X_j$ equals $\frac12\sum_{q,\pm}B_\pm(P)|\widehat\phi_\pm(q)|^2$ with orthonormal Fourier normalization on the torus. This follows by integrating in $y$ and using evenness in $z$. In each scale $\ell=1,2$ use a shell covariance $C_{\ell,\pm}\ge0$, with $P_1=A$, $P_2=b$, $B_{\ell,\pm}=B_\pm(P_\ell)$. Check

$$
 C_{\ell,\pm}B_{\ell,\pm}\le1-\delta_\ell,\qquad
 \sum_{\ell=1}^2\frac{C_{\ell,\pm}}{1-C_{\ell,\pm}B_{\ell,\pm}}\le u_R.
$$

Use the sum on the left as $u_\pm$, splitting the field into two independent fields with the summands as covariances. Omit zero modes and absent components. In a Gaussian integral insert the negative quadratic exponential for its own scale and compensate inside the expectation. Completing squares changes the covariance to $C_{\ell,\pm}$ and gives log normalization per volume tending to

$$
 D_\ell=\tfrac12\int_q\sum_\pm\log(1-C_{\ell,\pm}B_{\ell,\pm}).
$$

The sum over both signs of Fourier frequency counts the real sine and cosine degrees of freedom correctly. Put $c_\pm(z)=\int_q C_{\ell,\pm}(q)\cos(q\cdot z)$. At each scale the form variances are

$$
 v_s=c_+(0)+c_-(0)+c_+(z)-c_-(z),\qquad
 v_K=c_+(0)+c_-(0)-c_+(z)-c_-(z).
$$

**Gaussian Hölder step.** For jointly Gaussian linear forms $X_i=l_i^T G$ of variances $v_i>0$, $G$ of covariance $C$, the inequality
$\int h_i X_i^2/v_i\le G^TC^{-1}G$ for all inputs, $h_i\ge0$, implies
$\log\mathbb E\exp(\int h_i g_i(X_i))\le\int h_i\log\mathbb E e^{g_i(X_i)}$.
One proof, as in #351723 Lemma 2, first caps the continuous functions above. Let $G_t=C^{1/2}W_t$ for Brownian motion $W_t$, and $U_i(t,x)$ be the heat extension of $e^{g_i}$ with remaining Gaussian variance $(1-t)v_i$. Itô applied to $\exp\int h_i\log U_i(t,l_i^TG_t)$ gives drift divided by its value of
$\tfrac12[\|\int h_i r_i C^{1/2}l_i\|^2-\int h_i v_i r_i^2]$, where $r_i=\partial_x\log U_i$. This is nonpositive by testing against unit vectors and using the hypothesis and Cauchy–Schwarz. The functions below are uniformly bounded below on active forms for each fixed box, with bounded weights and variances bounded away from zero. Thus for capped functions the calculation works up to any time below 1 by Gaussian smoothing and finite measure, then bounded convergence and finally monotone convergence remove the restrictions. See also Chen, Dafnis & Paouris, Adv. Math. 280 (2015), 643 ff..

Use $h_j=d_j P_{\ell,j}v_j/(1-\delta_\ell)$ with measure $dy\,dz$. The required comparison is exactly the first covariance constraint. Conditional on the second field, whose corresponding form is $t$, the first scale contributes $d_j A_j/(1-\delta_1)$ times

$$
 F_j(v,t)=v\log M_j(v,t),\qquad
 M_j(v,t)=\int_{\mathbb R} e^{-\delta_1 g^2/2-\kappa(1-\cos(t+\sqrt v g))}\frac{dg}{\sqrt{2\pi}},
 \qquad \kappa=\frac{1-\delta_1}{\gamma_j v}.
$$

Indeed the compensating quadratic supplies $(1-\delta_1)g^2/2$ in the standard Gaussian integral. This applies to each $K$ form separately even though they are correlated.

### Angular majorants on a spatial cell

If $M(v)=(2\pi v)^{-1/2}\int e^{-H(y)/v}\,dy$ for fixed $H$ with Gaussian decay of the integrand, then $v\log M(v)+(v/2)\log v$ is convex by Hölder (the perspective of a convex log Laplace integral). Therefore for $0<l\le v\le u$, $v\log M(v)$ is bounded above by the linear chord of its endpoint values plus $(u-l)^2/(16l)$, since $(v\log v/2)''=1/(2v)$. Substituting $y=\sqrt v g$ works for each fixed $t$ and later for both second integrals.

At each endpoint expand $\exp(\kappa\cos x)$ and average the harmonics. Write $N_0=\sum_{m\ge0}n_m$, with $n_0=I_0(\kappa)$, $n_m=2I_m(\kappa)e^{-m^2v/(2\delta_1)}$ for $m>0$, $I_m$ the modified Bessel function. Then

$$
 M_j(v,0)=e^{-\kappa}N_0/\sqrt{\delta_1},\qquad
 M_j(v,t)/M_j(v,0)=1-\sum_{m\ge1}(n_m/N_0)(1-\cos mt)>0 .
$$

Use $L_j$ equal to the larger endpoint upper on $F_j(v,0)$ plus the chord error. We have throughout the cell $F_j(v,t)\le L_j+H_j(t)$, as follows.

* For $s$ use the construction of #348678. Take nonnegative dyadics $c_m\le\min_{v=l,u}(v/u)n_m/N_0$ for $1\le m\le12$, and $R_*(t)=1-\sum c_m(1-\cos mt)$. Then $H_s(t)=u\log R_*(t)$ works by concavity of log, mixing the ratio with 1 in proportions $v/u,1-v/u$. The code checks $\sum c_m<1/2$.
* For $K$ with $l>0.08$, take $e_m\le\min_{v=l,u}v n_m/N_0$, nonnegative, for $1\le m\le8$. Use
$$
 H_K(t)=-\sum_{m=1}^8 e_m(1-\cos mt).
$$
This follows from $\log(1-x)\le-x$ at each endpoint, then the same chord argument. The exponential of this residual is entire, which avoids finding a zero-free strip for a separate logarithm. When $l$ is smaller drop this residual using $M(v,t)\le M(v,0)$. For $l=0$ one may use $L_K=u\log(1/\sqrt{\delta_1})$.

### Second integration and thermodynamic limit

On each shell $b_j$ is proportional to $A_j$, with average obtained by rounding down $\epsilon_2\operatorname{avg}(A_j)(-H_j''(0))/(1-\delta_1)$ to a dyadic. This is only a choice of test function. The covariance constraints are verified separately. Where $b_j=0$ discard the nonpositive residual. Otherwise, with $v'$ the second variance, put

$$
 J_j(v')=v'\log\int_{\mathbb R}
 \exp\left[-\delta_2g^2/2+
 \frac{(1-\delta_2)A_j}{(1-\delta_1)b_j v'}H_j(\sqrt{v'}g)\right]\frac{dg}{\sqrt{2\pi}}.
$$

The ratio is constant on the cell and used by continuity at zeros. The second Gaussian Hölder step gives $d_j b_j J_j/(1-\delta_2)$. Bound $J_j$ above by $U_j$ via the same endpoint maximum plus chord error, with $H_j$ now fixed. The result is

$$
 f\ \ge\ E_R+\mu-\frac{2T}{n}P_0-\frac{T}{n}
 \left[c-4\int w+D_1+D_2+
 \int\sum_j d_j\left(\frac{A_j L_j}{1-\delta_1}
 +\frac{b_j U_j}{1-\delta_2}\right)d^3z\right].
$$

Here all sums and covariances initially use $V^{-1}\sum_{q\ne0}$. The compact spatial kernels are kept fixed after the uniform $o(V)$ error in section 2, so their torus transforms at grid frequencies are exactly the displayed continuum transforms for large boxes. All bounded shell data are Riemann integrable with finite cutoffs and log denominators at least $\delta_\ell$. Covariances converge uniformly on the compact spatial support by the bounded first moments and Riemann convergence. Each nonzero covariance used here has mass on open shells. In particular both variances are positive on the active compact regions ($K$ excludes radii below 0.2 and the plus covariance gives positive $s$ variance at zero). The first endpoint majorants may therefore be used after passing from finite to limiting variances at a cost $o(V)$ uniform in the second field, by continuity and periodicity in $t$. The second majorants follow in the same limit. This justifies the inequality without a population extrapolation.

## 4. Verification details

The verifier uses rational arithmetic, integer fixed point and mpmath.iv 1.3.0 at 55 decimal digits. The functions low and high read the exact signed binary endpoints, rejecting exceptional bit counts. Dyadic test choices use 44 fractional bits unless otherwise indicated. The choices have no optimization requirement. No inputs, population extrapolation, floating-point fit or lookup table of precomputed bounds are needed.

### Initial data and the new high-frequency tails

For an analytic integrand in $|\Im x|\le a$ with absolute line integrals bounded by $M$, the infinite trapezoid error with spacing $h$ is bounded by $2M/(e^{2\pi a/h}-1)$ here. Shift contours in each nonzero Fourier term of Poisson summation and sum the geometric majorant. All uses have uniform Gaussian decay in the given strip. Truncation errors are added separately.

Use $h=.02$, $a=.5$ for the free trace and radial transforms of $f_\mu$ and $g_\mu=\sqrt{f_\mu(1-f_\mu)}$. The radial measure is $k^2 dk/(2\pi^2)$ and the transform includes $\mathrm{sinc}(kz)=\int_0^1\cos(tkz)\,dt$. For $\omega=\beta(k^2/2-\mu)$, $x=\Re k$ one has $\Re\omega\ge x^2/.94-.612$. If $\cos(\Im\omega)<0$, then $|x|>\pi T$ and $\Re\omega>1.51$. Thus $|1+e^\omega|\ge .77e^{\Re\omega}$ throughout. The symbols $1/(1+e^\omega)$ and $e^{\omega/2}/(1+e^\omega)$ are bounded by $3e^{-x^2/.94}$ and $2e^{-x^2/1.88}$, respectively. The sinc costs at most $e^5$ for $0\le z\le10$. Including radial moments through fourth order, $3e^5\cdot6\sqrt{2\pi}$ bounds every required line norm by the Gaussian moments of $x^2+1/4$ and its square. The code checks that the trapezoid error plus omitted samples from 14 on is below $10^{-40}$, bounding the latter by a geometric series from $3h\,14^4 e^{-196/1.88}$ with the first successive ratio. Even integrands use half the full-line rule, and the zero term vanishes.

For $d=1.20,1.24,\ldots,3.56$, the new tail calculations reuse the same nodes in **composite Simpson** sums from $d$ to 14. On a double panel $[k,k+2h]$, the fourth derivative has magnitude at most

$$
 24\cdot16\ \frac{3(k+2h+1/2)^2}{2\pi^2}
 e^{-(k-1/2)^2/1.88}
$$

times $e^{z/2}$ if the sinc occurs. This follows by Cauchy on radius $1/2$ about each real point. Multiply by $2h^5/180$ and accumulate from the right. The continuous omitted tail is at most $3b(14+b/28)e^{-196/b}/(4\pi^2)$ with $b=1.88$ by integration by parts and the Gaussian tail inequality. In the spectral cost use four times the resulting upper integral of $f_\mu$ with radial measure. Subtract twice a lower sum for $f_\mu^2$, using the left radius squared and the smaller right occupation on each bin from $d$ to 13.98. Ignore the rest of that subtraction. The slope selector takes the steepest successive chords through the points $(\rho_i,\max(0,w_0-e_i))$ starting at the origin, with $w_0=.0129404$. The inequalities of section 2 only use checked nonnegative, decreasing slopes. Powers 2 through 10 are retained.

### Spatial kernels and spectral tests

A twice differentiable radial transform differs from the line through its endpoint values by at most $\Delta^2 M_2/8$, where $\Delta$ is the cell width and $M_2$ bounds the absolute second derivative. For a nonnegative radial density use one third of the second moment, by angular averaging. Thus the complete moment also suffices for every high tail. On each spatial cell with like-signed endpoint enclosures, take the two lower absolute endpoints less this error, rounded down. If both are positive, the square of the resulting affine interpolant is a minorant. Otherwise use zero. Omit $K$ below 0.2. For $w$ take the sum of the rounded jumps times the squared nonnegative lower absolute cell minima for the high kernels, capped by $\lambda$ times the minimum of the full $s$ minorant. This is rounded down, subtracted from the full scaled $s$ minorant before multiplication by $\gamma_s$, and its fourfold volume integral is rounded down separately. The code prints the latter as $100954197/2199023255552$. This is an exponent correction, not the net free energy improvement.

All spatial weights $P$ are piecewise quadratic, integrated against $4\pi r^2$ exactly up to the interval for $\pi$. To transform at $x>0$, take at every edge $r$, **including zero**, the polynomial on its left minus that on its right, zero outside. If this difference is $a+br+cr^2$ in the radial variable, sum the boundary terms

$$
 -r(a+br+cr^2)\frac{\cos(rx)}{x^2}
 +(a+2br+3cr^2)\frac{\sin(rx)}{x^3}
 +(2b+6cr)\frac{\cos(rx)}{x^4}
 -6c\frac{\sin(rx)}{x^5}
$$

and multiply by $4\pi$. This is the antiderivative of $r(a+br+cr^2)\sin(rx)/x$. For inverse transforms of constant shells retain just the first two terms with $b=c=0$ and use $1/(2\pi^2)$ instead. At $x=0$ integrate the mass directly.

The trigonometric sums use $A=2^{160}$. The code checks that $320000rx$ is integral and splits it into a multiple of 4096 and a remainder. For each of the two corresponding angles, the tabulated sine and cosine have modulus at most 1 after rescaling, with absolute error at most $2/A$ by interval checks. Angle addition with an integer floor after summation costs at most $9/A$ total (four input errors and one floor). Each of the four rational coefficients is bounded by $10^{12}$ and truncated within $1/A$. The error of each dot product before the inverse powers of $x$ is at most $10^5(9\cdot10^{12}+2)/A<10^{-29}$. The code adds this symmetric pad before applying the inverse powers. Integer products and sums have unbounded precision.

Use the same interpolation inequalities on the transforms to enclose $B$ and the variances. For the signed covariance difference use the sum of the two nonnegative densities in the moment bound. For $j(R|q|)$ use the ball coordinate moment $R^2/5$, and in the denominator of $u_R$ use the largest shell radius. With $t$ the resulting lower budget and $B^+$ the shell upper, choose $C$ by rounding down $\min(t/(1+tB^+),(1-\delta)/B^+)$, omitting the second term for $B^+=0$. The second scale uses the remaining budget after charging the first scale at its upper $B$. Recheck the joint inequality in rationals. A lower $B$ gives an upper logarithm for $D_\ell$. Boundary spheres may use either adjacent cell with its inequalities.

### One-dimensional integrations

With $t=\kappa/2<3$ in all Bessel calls, sum $I_m(\kappa)=\sum_{j\ge0}t^{m+2j}/(j!(j+m)!)$ through $j=24$, bounding the rest by the first omitted term divided by $1-t^2/(26(26+m))$. For $N_0$ after $m=12$ use $I_m\le e^{t^2}t^m/m!$ and successive majorant ratio at most $t e^{-27v/(2\delta_1)}/14$. Only the normalizing sum needs these higher modes, since the omitted angular deficits are nonnegative.

For low-variance $K$ endpoints use the trapezoid with spacing $1/4$ up to 15 and strip half-width $a=2$. For the second scale use spacing $1/5$ up to 24. In all these integrals the common strip norm factor is $e^{\delta a^2/2}/\sqrt\delta$, with the corresponding scale's $\delta$. Multiply it by the following additional bounds.

* For the first $K$ integral use $\exp(\kappa(\cosh(a\sqrt v)-1))$.
* The second $K$ integrand has angular term $-\sum_m h_m(1-\cos(m\sqrt{v'}g))$ in its exponent, where $h_m$ are the nonnegative weights of evalK2. Use $\exp(\sum_m h_m(\cosh(ma\sqrt{v'})-1))$ with $a$ the smaller of 2 and a downward dyadic for $.8/\sqrt{v'}$.
* For the second $s$ integral write $R_*=c_0+\sum c_m\cos(mt)$. Check $\sum c_m\cosh(1.2m)<c_0$, so its real part is positive on this strip. Choose $a\le2$ with $a\sqrt{v'}\le1.2$. Use $(c_0+\sum c_m\cosh(ma\sqrt{v'}))^p$ where $p=(1-\delta_2)A_s u/((1-\delta_1)b_s v')$. The positive real part justifies the analytic logarithm. On the real axis intersect the computed range with $R_*\le1$.

Each real tail is bounded by the Gaussian alone. With first omitted node $G$ and spacing $h$, the two-sided sample tail is at most $2h e^{-\delta G^2/2}/[\sqrt{2\pi}(1-e^{-\delta(2Gh+h^2)/2})]$. Add these errors before taking logs. The final lower expression evaluates to approximately $-0.81824054611314$. The verifier takes the exact lower binary endpoint and floors it to eight decimal places. The last line gives the rational interval for comparison with the claim.
