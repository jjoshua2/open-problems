# Unpolarized three-dimensional jellium at zero temperature, $r_s=1$

For the energy per electron in the balanced thermodynamic limit I propose

$$
 0.5021841\ \le\ \varepsilon\ \le\ 0.6468 \quad\text{(Hartree)} .
$$

The lower endpoint improves on the proposed $0.50115$ in [#352629](https://github.com/lefttosolve2/open-math-agents/pull/352629) by 0.0010341. The upper endpoint is the explicit one-sided allowance in the [problem](https://lefttosolve.com/physics/p/ground-state-energy-of-the-three-dimensional-uniform-electro-p-0124). That PR proposes a better upper endpoint separately. The width target of $10^{-4}$ remains open.

**Main change.** I complete a local operator row with two orthogonal rows, one per spin. Their outputs create pairs with equal spin. A momentum cutoff on the pair, followed by a commutator estimate, converts the discarded norm into a calculable gain. It also changes the effective one-body spectrum, so the filling calculation has to be redone. No pairing assumption about the ground state is involved.

**Numerical change.** A translated Gauss rule and a degree-eight interpolant on each mesh interval replace the previous second-derivative majorant. Separating the two primitive arguments before differentiating avoids internal crossings of moving boundaries. The entire new pair term is polynomial on each such interval.

**Provenance.** This is an Apache-2.0 derivative of the lower part of [jjoshua2 #352629, commit 3eee2bf3](https://github.com/jjoshua2/open-math-agents/commit/3eee2bf33358f32c57905bc92e0426d43f47fc4a) (zero mode, signed compact smearing, rational normalization, interval utilities, primitive construction), building on [detochenko #350635, commit 25323ffd](https://github.com/detochenko/open-math-agents/commit/25323ffd66b9aefa717bfda79d675f2e8bcf51a5) (Theorem A, three-mode data and original angular reduction). I use their radial and angular arrays and the same signed charge. The verifier includes all integer data in plain text. The shifted chemical potential, scale on $g,h$, and zero-mode parameters are retuned. All checks are rerun here, with no dependency on the correctness of any pending endpoint.

## Analytical lower bound

The starting points are detochenko's density-wave estimate (#350635, Theorem A) and the signed smearing and zero-mode refinement of jjoshua2 (#352629). We give the details to specify all constants. Use Hartree units, the torus $\Lambda$ of side $L$, volume $V=L^3$, and $n=N/V=3/(4\pi)$. Write $\int_k$ for the measure $d^3k/(2\pi)^3$ in momentum space, or $s^2 ds/(2\pi^2)$ after angular averaging. The corresponding torus notation is $V^{-1}\sum_k$ with $k\in(2\pi/L)\mathbb Z^3$.

### A signed smearing with nonnegative Coulomb remainder

Take real weights $w_j$ with sum one and radii $r_j>0$. Let $\rho$ be the sum of these weights times the respective unit-mass uniform ball densities. Its Fourier transform is real,
$$
 \eta(q)=\sum_j w_j\,j_0(r_j|q|),\qquad
 j_0(x)=3(\sin x-x\cos x)/x^3,\qquad j_0(0)=1 .
$$
For $v_1=\rho*\rho*|\cdot|^{-1}$ we have $\widehat v_1(q)=4\pi\eta(q)^2/|q|^2\ge0$. Write $W(x)=1/|x|-v_1(x)$. The signed radial density of $\rho*\rho$ is $D(s)$, including the radial Jacobian. For each ordered pair of balls of radii $a,b$, set $m=\max(a,b)$, $l=|a-b|$, $u=a+b$. Its contribution to $D(s)/s$, before multiplying by the two weights, is
$$
 \begin{cases}
 3s/m^3,&0\le s\le l,\\
 3(u-s)^2(s^2+2us-3l^2)/(16a^3b^3),&l<s<u,\\
 0,&s\ge u .
 \end{cases}
$$
Indeed multiply their intersection volume by $4\pi s$ and divide by the two ball volumes. For partial overlap the two cap heights are $a-(s^2+a^2-b^2)/(2s)$ and $b-(s^2+b^2-a^2)/(2s)$, and a cap of height $h$ on radius $a$ has volume $\pi h^2(a-h/3)$.

The spherical average of $1/|x-y|$ over $|y|=s$ is $1/\max(|x|,s)$ by direct angular integration. Thus
$$
 rW(r)=\int_r^\infty(s-r)\frac{D(s)}s\,ds,
$$
a compactly supported piecewise polynomial. Because the weights may have either sign, we check nonnegativity directly. The checker integrates the polynomial pieces backwards, verifies total mass one, and on each subinterval linearly rescaled to $[0,1]$ writes the degree-$d$ power coefficients $p_k$ in the Bernstein basis with coefficients $\sum_{k\le j}p_k\binom jk/\binom dk$. These identities follow by expanding $(x+(1-x))^{d-k}x^k$. Nonnegative coefficients suffice since the basis functions are nonnegative. Subdivision only replaces one required inequality by both child inequalities.

Integrating the larger ball's potential $(3/m-r^2/m^3)/2$ over the smaller ball gives the self coefficient. Expanding $\eta(q)$ to second order at zero gives the background coefficient:
$$
 C_{\rm self}=\frac{v_1(0)}2
 =\frac12\sum_{i,j}w_i w_j
 \left[\frac{3}{2m_{ij}}-\frac{3\min(r_i,r_j)^2}{10m_{ij}^3}\right],
 \qquad
 C_{\rm back}=\frac n2\int W(x)\,d^3x
 =\frac3{10}\sum_j w_j r_j^2 ,
$$
where $m_{ij}=\max(r_i,r_j)$ and $j_0(x)=1-x^2/10+O(x^4)$.

The periodic neutral interaction uses the mean-zero Green function $\varphi_L$ with Fourier coefficients $4\pi/|q|^2$ for $q\ne0$, and self term $N\xi_L/2$ with $\xi_L=\lim_{x\to0}(\varphi_L(x)-1/|x|)$. Subtracting the mean-zero periodic $v_1$ from $\varphi_L$ gives the periodization of $W$ minus $V^{-1}\int W$. In a sufficiently large box there are no image terms near zero, so the mean-zero periodic $v_1$ at zero equals $\xi_L+2C_{\rm self}+V^{-1}\int W$. Discard the nonnegative periodization of $W$ on pairs. Completing the square for the periodic $v_1$ cancels the Ewald self term, and the pair and diagonal means together cost $N^2\int W/(2V)$. Therefore
$$
 H_N\ge \mathcal T+\frac1{2V}\sum_{q\ne0}\widehat v_1(q)b_q^\dagger b_q
       -N(C_{\rm self}+C_{\rm back}),
 \qquad b_q=\sum_j e^{iq\cdot x_j},
$$
with $\mathcal T$ the kinetic energy. The $v_1$ Fourier series converges absolutely since $\eta(q)=O(|q|^{-2})$ at infinity.

### One-body commutators

Let $f_{i\alpha},g_{i\alpha},h_{i\alpha}$ be real continuous piecewise affine functions of momentum magnitude on $[0,T]$, extended by zero above $T$. No sign conditions are imposed. Require
$$
 2\sum_\alpha\int_k f_{i\alpha}^2<1\quad\text{for each }i.
$$
Let $c(q)$ be a real unit vector and $\beta(q)\in[0,1]$, piecewise constant on finitely many radial shells. Take $\beta=0$ beyond the cutoff. Define
$$
 \kappa_i(s,t)=\sum_\alpha(f_{i\alpha}(s)g_{i\alpha}(t)+h_{i\alpha}(s)f_{i\alpha}(t)),
 \qquad \kappa_q=\sum_i c_i(q)\kappa_i.
$$
For a normalized $N$-particle state $\Psi$, write expectations as angle brackets. With spin label $\sigma$ and occupation $n_{k\sigma}=a^\dagger_{k\sigma}a_{k\sigma}$, set
$$
 A_{q,i}=\sum_{k,\sigma}\kappa_i(|k|,|k+q|)a^\dagger_{k+q,\sigma}a_{k\sigma},\qquad
 A_q=\sum_i c_i(q)A_{q,i}.
$$
The same sum with coefficient one gives $b_q$. From $\{a_r,a_s^\dagger\}=\delta_{rs}$ and $\{a_r,a_s\}=0$ the commutators $[b_q^\dagger,A_q]$, $[A_q^\dagger,A_q]$ are respectively
$$
 \sum_{k,\sigma}\kappa_q(|k|,|k+q|)^j(n_{k\sigma}-n_{k+q,\sigma}),\qquad j=1,2.
$$
Call their expectations $M_q,B_q$, and let $\alpha_q=\|A_q^\dagger\Psi\|^2$, $X_q=\|b_q\Psi\|=\|b_q^\dagger\Psi\|$. The latter equality holds because $b_q$ is multiplication. Thus
$$
 |M_q|\le X_q(\sqrt{\alpha_q+B_q}+\sqrt{\alpha_q}),
 \qquad
 \beta(1-\beta)(\sqrt{\alpha_q+B_q}+\sqrt{\alpha_q})^2
 \le \alpha_q+\beta B_q
$$
by Cauchy–Schwarz. With $w(q)=\sqrt{8\pi\beta(1-\beta)}\,\eta(q)/|q|$ it follows from $2xy\le x^2+y^2$ that
$$
 \tfrac12\widehat v_1(q) X_q^2\ \ge\ w(q) M_q-\beta(q)B_q-\alpha_q .
$$
This holds also for either sign of $\eta$, at its zeros and at $\beta=0,1$. We can sum only on the bounded support of the test functions, dropping other nonnegative density energies.

### Local row and zero Fourier mode

The unit vector inequality gives $\alpha_q\le\sum_i\|A_{q,i}^\dagger\Psi\|^2$. For each row $i$ suppress the index and put
$$
 F_{\alpha\sigma}(x)=V^{-1/2}\sum_k f_\alpha(|k|)e^{ik\cdot x}a_{k\sigma},
 \qquad
 Z(x)=\sum_{\alpha,\sigma}(F^\dagger_{\alpha\sigma}G_{\alpha\sigma}-F_{\alpha\sigma}H_{\alpha\sigma}^\dagger),
$$
with $G,H$ defined in the same way. Anticommuting $F$ and $H^\dagger$ changes only a spatial constant. Thus $\int_\Lambda e^{-iq\cdot x}Z(x)\,dx=A_{q,i}^\dagger$ for $q\ne0$. The zero coefficient is
$$
 Z_0=\sum_{k,\sigma,\alpha}\big[f_\alpha(g_\alpha+h_\alpha)n_{k\sigma}-f_\alpha h_\alpha\big].
$$
By Parseval, extending the nonnegative row costs over all nonzero momenta gives $\int_\Lambda\|Z(x)\Psi\|^2dx-\|Z_0\Psi\|^2/V$. For a real number $a_i$ use $\|Z_0\Psi\|^2/V\ge2a_i\langle Z_0\rangle-Va_i^2$ by completing the square. The operator row $(F^\dagger,-F)$ times its adjoint is the scalar $2V^{-1}\sum_{\alpha,k}f_\alpha^2\le1$ for sufficiently large boxes by the strict continuum bound. Consequently
$$
 \int_\Lambda\|Z(x)\Psi\|^2dx\le
 \sum_{k,\sigma,\alpha}
 [g_\alpha^2\langle n_{k\sigma}\rangle+h_\alpha^2(1-\langle n_{k\sigma}\rangle)]
$$
by applying the row to $(G\Psi,H^\dagger\Psi)$ and using spatial orthogonality.

### Radial reduction and filling

Define
$$
 C_g(s)=\sum_{i,\alpha}g_{i\alpha}(s)^2,\quad
 C_h(s)=\sum_{i,\alpha}h_{i\alpha}(s)^2,\quad
 Z_a(s)=\sum_{i,\alpha}a_i f_{i\alpha}(s)(g_{i\alpha}(s)+h_{i\alpha}(s)),
$$
$$
 C_H=\int_k C_h+2\sum_{i,\alpha}a_i\int_k f_{i\alpha}h_{i\alpha}
            +\tfrac12\sum_i a_i^2 .
$$
For each $s,t$ let $K(s,t)$ denote
$$
 \int_{|s-t|}^{s+t}
 \left[
 \sum_i\kappa_i(s,t)c_i(q)\sqrt{8\pi\beta(q)(1-\beta(q))}\,\eta(q)
 -q\beta(q)\sum_{i,l}\kappa_i(s,t)\kappa_l(s,t)c_i(q)c_l(q)
 \right]dq,
 \qquad I(s)=\int_0^T t[K(s,t)-K(t,s)]\,dt .
$$
The radial one-body energy is
$$
 \lambda(s)=s^2/2-C_{\rm self}-C_g(s)+C_h(s)+2Z_a(s)+I(s)/(4\pi^2s)
$$
for $0<s\le T$, and $s^2/2-C_{\rm self}$ beyond. Indeed the coefficient produced by the two commutators at $k$ is the momentum sum divided by $V$ of $w\kappa_q-\beta\kappa_q^2$ at $(|k|,|k+q|)$ minus its value at $(|k-q|,|k|)$. After changing to $t=|k\pm q|$, $q\,dq=st\,|d\cos\theta|$ gives precisely $I(s)/(4\pi^2s)$ with the radial measure. This coefficient is bounded even near zero by the original three-dimensional integral. The sums converge uniformly in external momentum on the support. A ball $|q|\le r$ contributes $O(r^2)$ uniformly to both integral and lattice sum by the $C/|q|$ majorant and counting lattice shells, omitting $q=0$. Outside this ball there are bounded derivatives off finitely many spheres, whose lattice boundary cubes have total volume $O_r(1/L)$ uniformly under translation. Let $L$ tend to infinity and then $r$ to zero. Other compact momentum sums use ordinary Riemann convergence.

Summing these estimates gives a total energy lower bound $\sum_{k,\sigma}\lambda(|k|)\langle n_{k\sigma}\rangle-2VC_H-NC_{\rm back}-o(V)$. For $\mu<T^2/2-C_{\rm self}$, use $\sum\langle n_{k\sigma}\rangle=N$ and $0\le\langle n_{k\sigma}\rangle\le1$ and take the thermodynamic limit. With $Y(s)=s(\mu-\lambda(s))$, this gives
$$
 \varepsilon\ge\mu-C_{\rm back}
 -\frac2n\left[C_H+\frac1{2\pi^2}\int_0^T s\,Y(s)_+\,ds\right].
$$
The factor two counts the spins. This is a lower bound in the required balanced sector, without imposing a Fermi sea or any prescribed occupations.

### Retaining a pair creation channel

Fix $i$ and suppress this index. The pointwise row estimate for $Z$ leaves an orthogonal subspace. We use it before integrating in $x$. Write
$$
 B=(F_{\alpha\sigma}^\dagger,-F_{\alpha\sigma})_{\alpha,\sigma},
 \qquad \xi=(G_{\alpha\sigma}\Psi,H_{\alpha\sigma}^\dagger\Psi)_{\alpha,\sigma},
 \qquad B\xi=Z\Psi.
$$
For a group $J$ of the $\alpha$ indices, choose a nonnegative weight $d_J$ with
$d_J\sum_{\alpha\in J}\int_k f_\alpha^2<1$.
In particular $d_J=2$ works for the whole row with our strict norm check. For each spin take a row $D_{J,\sigma}$ supported only on the second slots of this spin and group, with entries $\sqrt{d_J}F_{\alpha\sigma}^\dagger$. Then
$$
 D_{J,\sigma} B^\dagger
   =-\sqrt{d_J}\sum_{\alpha\in J}F_{\alpha\sigma}^\dagger F_{\alpha\sigma}^\dagger=0,
 \qquad
 D_{J,\sigma}D_{J,\sigma}^\dagger
   \le \frac{d_J}{V}\sum_{\alpha\in J,k} f_\alpha(|k|)^2\le 1
$$
for sufficiently large boxes, by the canonical anticommutation relations (CAR). Different spins and disjoint groups use disjoint slots. Stacking $B$ and all these rows gives a contraction, since its product with its adjoint is block diagonal and bounded by the identity. Thus the previous upper bound on $\int_\Lambda\|Z\Psi\|^2 dx$ may be decreased by
$$
 \sum_{J,\sigma}d_J\int_\Lambda
 \Big\|\sum_{\alpha\in J}F_{\alpha\sigma}^\dagger(x)H_{\alpha\sigma}^\dagger(x)\Psi\Big\|^2dx.
$$
This uses none of the separate zero Fourier mode saving, which was a subtraction from the integral of $\|Z\Psi\|^2$.

Write
$$
 L_J(s,t)=\sum_{\alpha\in J}
 [f_\alpha(s)h_\alpha(t)-h_\alpha(s)f_\alpha(t)] .
$$
For one spin the Fourier coefficient of the pair creator with total momentum $p$ (integral against $e^{ip\cdot x}$) is
$$
 P_p^\dagger=\frac12\sum_k L_J(|k|,|p-k|)\,a_{k\sigma}^\dagger a_{p-k,\sigma}^\dagger .
$$
The half removes double counting. The fixed point $k=p/2$ contributes zero. For fixed $p$, distinct unordered pairs are disjoint, so their even monomials commute. For a single pair the commutator of annihilator with creator is $1-n_{k\sigma}-n_{p-k,\sigma}$. Consequently
$$
 \|P_p^\dagger\Psi\|^2\ge\langle[P_p,P_p^\dagger]\rangle
 =\tfrac12\sum_k L_J(|k|,|p-k|)^2
        (1-\langle n_{k\sigma}\rangle-\langle n_{p-k,\sigma}\rangle).
$$
Parseval gives $V^{-1}\sum_p\|P_p^\dagger\Psi\|^2$. Before applying the commutator bound, retain only $|p|>Q_J$ for a chosen cutoff. This is legitimate because each norm square is nonnegative, regardless of the signs of the commutators. After substitution, exchange $k$ and $p-k$ in one occupation term. Both spin copies contribute to the constant term, whereas the coefficient at a given spin occupation comes from one copy.

Restoring all groups and row indices, put
$$
 R(s)=\sum_{i,J}d_{iJ}\int_t L_{iJ}(s,t)^2 p_{Q_{iJ}}(s,t),\qquad
 p_Q(s,t)=\frac{((s+t)^2-Q^2)_+-((s-t)^2-Q^2)_+}{4st},
$$
where now $\int_t=\int_0^T t^2\,dt/(2\pi^2)$. The fraction is the angular proportion with $|\mathbf s+\mathbf t|>Q$ since the cosine of the angle is uniform on $[-1,1]$. Values on zero radii can be defined by angular averaging directly. The discrete expression uses $V^{-1}\sum_{k'}$ and $\mathbf 1_{\{|k+k'|>Q\}}$ instead. It converges uniformly in the external lattice momentum on the bounded support, since the exceptional spheres have uniformly bounded area and the integrands are bounded with bounded derivatives off them. Hence the gain in the **total energy** is bounded below by
$$
 V\int_s R(s) - \sum_{k,\sigma}R(|k|)\langle n_{k\sigma}\rangle - o(V).
$$
Thus use $\lambda(s)-R(s)$ and $C_H-\tfrac12\int_s R(s)$ in place of $\lambda(s)$ and $C_H$ in the filling bound. In particular $Y(s)$ increases by $sR(s)$ **before** taking the positive part. No assumed occupations enter this step.

For radial integration write
$$
 J_Q(s,t)=\tfrac12\left[((s+t)^2-Q^2)_+-((s-t)^2-Q^2)_+\right],\qquad
 K_{iJ}(s)=\int_0^T t\,L_{iJ}(s,t)^2 J_{Q_{iJ}}(s,t)\,dt.
$$
Then $sR(s)=\sum d_{iJ}K_{iJ}(s)/(4\pi^2)$ and the subtraction from $C_H$ is $\sum d_{iJ}\int_0^T sK_{iJ}(s)\,ds/(16\pi^4)$. If the knots and $Q$ align with a common mesh, at an aligned $s$ the integrand is piecewise polynomial of degree at most five in $t$ on that mesh. The three-point Gauss rule is exact there. More generally $K_{iJ}$ has degree at most eight on each open mesh cell in $s$. Split $t$ at the original knots and moving lines $t=Q-s,s-Q,s+Q$. Their order inside the interval changes only at mesh boundaries. The joint polynomial degree is at most seven and integration with affine limits adds at most one.

### Parameters and final inequality

For each $i=1,2,3$ take one group consisting of all three $\alpha$ and $d_J=2$. The strict row norm proves its admissibility. The three pair cutoffs are $184h,204h,204h$, where $h=0.0199912$ is the mesh spacing (distinct from the functions $h_{i\alpha}$). In the program the array K at the outer nodes sums the three $K_{iJ}$ without their common factor two. Denote the new radial argument by $Y_*(s)=s(\mu-\lambda(s)+R(s))$. The bound evaluated below is

$$
 \varepsilon\ge \mu-C_{\rm back}-
 \frac{2}{n}\left[
 C_H-\underbrace{\frac{1}{4\pi^2}\int_0^T s\,[sR(s)]\,ds}_{\text{pair credit}}
 +\underbrace{\frac{1}{2\pi^2}\int_0^T s\,(Y_*(s))_+\,ds}_{\text{filling loss}}\right].
$$

The program sets $\mu=2.67704817-C_{\rm self}$ and $a=(0.001253145,0.000776630,-0.000028227)$. The tabulated functions are divided by $10^6$ and interpolated linearly in radial momentum. Both $g,h_{i\alpha}$ are also multiplied by $b=0.999524754$. Each $f$ row is rescaled as specified below. The piecewise constants $\beta$ are the stored integers divided by $10^9$, and $c$ is the indicated integer vector divided by its Euclidean norm, with nonzero norm and $0\le\beta\le1$ checked. The retained pairs can have momentum beyond the support of the density-wave weights, and are integrated all the way to $2T$ in pair momentum.

## Certification

### Normalization

A shell with integer endpoints $A,A+D$ has physical radii $h(A+D x)$ for $x\in[0,1]$. In the square of a linear interpolant the three moments required are
$$
 60\int_0^1(A+Dx)^2 x^j\,dx
 =60A^2/(j+1)+120AD/(j+2)+60D^2/(j+3),
 \qquad j=0,1,2.
$$
All divisions here are exact in integers. Multiply the integrated squares by the shell length in mesh units and the common factor $h^3/(60\cdot 2\pi^2\cdot 10^{12})$. This computes the three initial row norms and the unscaled $C_h$ integral. Use the lower endpoint of $\pi$ in those positive expressions. The code takes a downward multiple of $10^{-12}$ for each $f$ scale via integer square root and rechecks strict normalization exactly. It uses polarization for $\int f h_{i\alpha}$ and interval division by $\pi^2$ for the signed cross term. Thus in the final calculation CH is an enclosure of an **upper surrogate** for $C_H$. The unscaled squared-norm component uses the rational upper estimate, scaled by $b^2$.

### Arithmetic conventions

The tests assume ordinary IEEE-754 binary64 arithmetic with gradual underflow and conventional sums and dot products of the displayed terms in any order (FMA is also safe). Invalid operations, division by zero and overflow are set to raise. Rationals are bracketed by comparing with the exact binary value and adjusting by one neighbor if necessary. The integral data loaded as binary64 integers are exactly representable, with squared norms evaluated using Python integers. Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ with successive alternating partial sums brackets $\pi$. Square root endpoints are checked by outward squaring, widening separately for very small arguments.

The interval type V uses adjacent outward neighbors for elementary operations. With $u=2^{-52}$ and $\gamma_m=mu/(1-mu)$, accumulation errors are bounded by $\gamma_m$ times the sum of absolute terms, by expanding the products of the elementary rounding factors. The upper bound on the sum of magnitudes is itself inflated using $1/(1-\gamma_m)$. For a nonnegative dot of length $k$ use $m=4k+20$, and for cumulative or ordinary sums of $k$ elements use $m=k+4$. Positive and negative parts give general matrix products and prefixes. The auxiliary $2^{-900}$ covers accumulated additive underflows (fewer than $10^6$ terms in any one reduction, with error per operation at most $2^{-1074}$ in addition to the relative bound). The other operations of V widen individually.

For the dense panel calculations only, Ball represents a centre $x$ and absolute radius $r$. Conversion uses the maximum distance of the computed centre to the endpoints rounded outwards. The following bounds explain the constants.

* For basic operations include $2^{-50}$ times the absolute computed centre. This exceeds the error relative to the rounded result for normal values. For input radii $r,t$ add $r+t$ for sums and differences, or $|x|t+r(|y|+t)$ for a product.
* For a length-three dot product use the corresponding sum of product radii plus $2^{-47}\sum |xy|$, which dominates $\gamma_6\sum|xy|$. All radius calculations here combine nonnegative terms and have under 32 rounding steps on a path, so inflation by $1+2^{-40}$ covers downward rounding, including the inflation operation.
* For a signed sum of fewer than 4096 centres the allowance is $2^{-39}$ times their computed absolute sum, in addition to the sum of radii. This dominates $\gamma_{4096}$ and both positive sums are inflated by $1+2^{-36}$ before outward conversion to interval endpoints.
* Each of these three bounds includes a further absolute $2^{-850}$, more than enough for additive underflow. Within one bound at most 4096 terms are accumulated, with at most 32 local operations per term, and a local underflow in a radius sum before multiplication can be enlarged by at most $2^{128}$ (the only such factors are enclosed nodal fields of size at most 10 or their dot-product radii). For scale, all panel primitives are bounded by $2T\cdot6$ or $(2T)^2/2$, each kernel by 600, and the other weighted factors by $20h$. Subsequent operations propagate the complete radius.

### Evaluating the signed charge transform

At $0\le x\le1.1$ the series of $j_0$ starts at 1 and successive signed terms are obtained by multiplying by $-x^2/(2k(2k+3))$ for $k\ge1$. Their magnitudes decrease, so the partial sums through 12 and 13 bracket the value. Otherwise the lower endpoint is checked to exceed 1. Reduce by an integer multiple of $\pi/2$, checking the absolute reduced argument is below 1. The chosen integer need not be optimal. Evaluate sine through degree 25 and cosine through 24 with absolute Lagrange remainders bounded by $1/26!$ and $1/25!$, then use the quadrant to recover the two functions. This proves the primitive table bounds below without relying on library trigonometric rounding.

### Primitive tables and the nodal quadrature

Use $d=h/8$. For each primitive, tabulate values at integer multiples of $d$ from zero to $2T$ using prefix sums. A full table interval is inside one transfer cell, and any derivative jump at its boundary is irrelevant to the integral. The quadratic primitives integrate $q\beta c_i c_j$ directly. The pair primitive $\tfrac12(q^2-Q^2)_+$ is explicit. For the linear primitives the code integrates $\eta$ before multiplying by the constant factor on that cell. Its sixth derivative is bounded by 1 using the checked sixth absolute charge moment. The three-node Gauss error is therefore at most $d^7/2016000$ per step before multiplication. Signed prefix sums are computed as differences of two nonnegative prefix sums with separate outward bounds.

For the four Gauss points needed below, evaluate each primitive at a general argument by degree-8 Lagrange interpolation on its own $h$-cell from the nine table values. The primitives are extended evenly using the absolute table index. No interpolant crosses a change of formula in its interior. The quadratic and pair primitives are interpolated exactly apart from interval arithmetic. For $\Phi_i$, the ninth derivative has modulus at most 3, so even the crude bound $3h^9/9!$ on the interpolation error suffices. The routine adds this pad to all three kinds of primitive.

For a fixed radial node $s=(8m+r)d$, $0\le r<8$, write $t=(8j+x)d$ with $0\le j<952$ and $0\le x\le8$. Split this panel at the distinct sorted values in $\{0,r,8-r,8\}$. Each subpanel stays within fixed cells for both $s+t$ and $s-t$. In fact on an open subpanel $(l,u)$ their cell indices in units of $h$ are respectively
$$
 m+j+\lfloor(r+l)/8\rfloor,\qquad
 m-j+\lfloor(r-u)/8\rfloor .
$$
Thus for each residue and subpanel the fractional offsets at the quadrature points are independent of $m,j$, allowing reuse of the interpolated tables. The factors $f,g,h$ in $t$ are affine there, so $t\kappa_i\kappa_j\Delta_{ij}$ and $tL^2J_Q$ have degree at most five. The four-node Gauss rule is exact for them.

For a smooth subpanel of length $a$, the $n$-point Gauss error bound is $a^{2n+1}(n!)^4\sup|F^{(2n)}|/((2n+1)((2n)!)^3)$. This follows by integrating the remainder of Hermite interpolation at the nodes and using the squared norm of the monic shifted Legendre polynomial. For the remaining terms $t k\Phi_i$, $|k|\le600$, $|\partial_t k|\le60000$ by the six-product formula. The first three derivative bounds of $tk$, beginning at order zero, are $20\cdot600$, $600+20\cdot60000$, and $2\cdot60000$, with higher orders zero. Derivatives of $\Phi_i(s+t)$ and $\Phi_i(|s-t|)$ through order eight starting at order six have modulus at most 3. Using $\sum a^9\le20h^8$, Leibniz's rule gives the nodal error in $I$ bounded by
$$
 \frac{(4!)^4}{9(8!)^3}\,20h^8\cdot3\cdot2\cdot2\cdot3\,
 [20\cdot600+8(600+20\cdot60000)+28\cdot2\cdot60000]<1.35\cdot10^{-13}.
$$
The discrete factors count the three modes, two orientations, two primitive arguments and the derivative bound. The primitive evaluation errors are already included separately in the interval node values.

### Radial interpolation without a curvature majorant

Here $Y$ denotes the updated function $Y_*$ in the final inequality. Put $h=0.0199912$. There are 150 radial shells ending at $T=952h=19.0316224<20$, and 180 momentum-transfer cells ending at $1102h$. All their edges are integer multiples of $h$. Divide the outer radial integral into 952 intervals $[mh,(m+1)h]$. In each, interpolate the updated $Y(s)=s(\mu-\lambda(s)+R(s))$ at the nine equally spaced points $s_i=(m+i/8)h$, $0\le i\le8$. At zero use the continuous extension and at $T$ use the value from inside. The following argument controls the interpolation remainder even though the primitives have derivative jumps.

Write $\Phi_i(x)=\int_0^x c_i(q)\sqrt{8\pi\beta(q)(1-\beta(q))}\,\eta(q)\,dq$ and $\Phi_{ij}(x)=\int_0^x q\beta(q)c_i(q)c_j(q)\,dq$. Consider **one primitive at a time**, with argument $s+t$ or $|s-t|$, in each term of $I(s)$. Cut $0\le t\le T$ at the radial shell edges and at the boundaries of the primitive's pieces. For $s+t$ the moving cuts are $q_j-s$ of slope $-1$. For $|s-t|$ they are $s\pm q_j$ of slope $+1$, including $s$ itself. Here $q_j$ includes zero and the end of the support, beyond which the primitive is constant. Within the open outer interval no two distinct moving cuts in this single list cross and none can cross a fixed edge, because every possible crossing with a fixed edge is a multiple of $h$. There are at most $150+2\cdot180+1<520$ pieces. On a piece $[a(s),a(s)+w(s)]$, change variables to $t=a(s)+u w(s)$, $0\le u\le1$. At fixed $u$, the width $w$, the argument $q$ and $t$ are affine in $s$, with all three slopes of modulus at most one. In particular the sign of the slope of a moving boundary in each list ensures $|q'|\le1$. The integral uses the factor $w$; pieces which shrink to zero at endpoints pose no problem.

On this parametrization each kernel $k=\kappa_i(s,t)$ or $\kappa_i(t,s)$ has degree at most two. The quadratic primitive $\Phi_{ij}$ has degree at most two on each piece. Hence $wt k_i k_j\Phi_{ij}$ has degree at most eight, and the local kinetic and one-body terms in $Y$ have degree at most three. Each term in $sR(s)$ has degree at most eight by the aligned pair argument above. These parts have zero ninth derivative. For a linear primitive $\Phi_i$, its first derivative on each transfer cell is a constant of modulus at most 3 times the signed charge transform $\eta$. For every integer $d\ge1$, $|\eta^{(d)}|\le\sum_r |m_r|r^d\le1$ by the characteristic-function representation and the checked first absolute moment with radii $r<1$ and weights $m_r$. Thus at fixed $u$ every derivative of $\Phi_i(q)$ of order 2 through 9 has modulus at most 3.

Here are explicit Taylor-coefficient bounds around an arbitrary interior $s$, at fixed $u$. Each radial function on the piece has absolute value at most 10 and slope in $s$ of modulus at most 1000 (also for a function of $t$, since $|t'|\le1$). Each $k$ sums six products. Summed over the pieces, the absolute Taylor coefficients of $wt k$ are bounded coefficient by coefficient by $6P$, where
$$
 P(x)=(20+520x)(20+x)(10+1000x)^2.
$$
Indeed the widths at the expansion point sum to $T<20$ and their absolute slopes sum to at most 520. Multiplying coefficients, integrating over $u$ and counting three modes, two orientations and two primitive arguments gives
$$
 \frac{|I^{(9)}|}{9!}\le 3\cdot2\cdot2\cdot6\cdot3
 \sum_{j=0}^4\frac{[x^j]P(x)}{(9-j)!}
 =\frac{85916144525}{21}<4.1\cdot10^9.
$$
The piece formulas extend one-sided to the outer endpoints, and give the continuous values of $I$ there. Differentiation used only finite sums and smooth integrands on fixed compact $u$ intervals.

For $s_i\le s\le s_{i+1}$, $\prod_{j=0}^8|s-s_j|\le(h/8)^9(i+1)!(8-i)!\le(h/8)^9 8!$. By the interpolation remainder theorem the exact nodal interpolant $p$ of $Y$ thus satisfies
$$
 |Y-p|\le \frac{4.1\cdot10^9}{4\pi^2}\left(\frac{h}{8}\right)^9 8! < 1.61\cdot10^{-11}.
$$

### Positive part in Bernstein form

Use $x=(s-mh)/h$ on an outer interval. Convert the nine nodal values to Bernstein coefficients of degree 8 by inverting the matrix $[B_{8,j}(i/8)]_{i,j=0}^8$ in rational arithmetic, where $B_{8,j}(x)=\binom8j x^j(1-x)^{8-j}$. This matrix is nonsingular by uniqueness of interpolation. Enclose signed matrix products with the computed nodal intervals, and add the uniform remainder to each upper coefficient (the basis sums to one). Subdivision by the de Casteljau recursion preserves an upper polynomial, since every step is a convex combination. On each resulting interval $[l,r]$ with upper coefficients $b_j$, the nonnegative Bernstein basis gives
$$
 (Y(s))_+\le\sum_{j=0}^8 (b_j)_+ B_{8,j}\left(\frac{s-l}{r-l}\right).
$$
Integrate this bound with the radial factor $s$. Each basis function contributes $(r-l)((9-j)l+(j+1)r)/90$, by the elementary beta integral. Sum these contributions and divide by $2\pi^2$. Thus a possible zero crossing inside any cell needs no numerical root selection.

### Check of the permitted upper endpoint

Fill the lowest $N/2$ plane waves for each spin, breaking shell ties arbitrarily. Their limiting momentum ball $B$ has radius $k_F=(9\pi/4)^{1/3}$ since $n=k_F^3/(3\pi^2)$. This Slater determinant is in the specified sector. The direct term vanishes with the zero Fourier coefficient, and exchange between occupied orbitals of equal spin gives the negative term below (the spin factor cancels the factor $1/2$ in the interaction). The periodic self constant per particle vanishes as $O(1/L)$ by scaling the Green function. The momentum sums converge by ordinary ball counting away from the diagonal. At separation below $\delta$, omitting zero, the $1/|q|^2$ singularity costs $O(\delta)$ uniformly by counting lattice shells. Thus the trial energy per particle tends to
$$
 \frac{3k_F^2}{10}-
 \frac1n\int_{B}\frac{d^3k}{(2\pi)^3}\int_B\frac{d^3k'}{(2\pi)^3}
 \frac{4\pi}{|k-k'|^2}
 =\frac{3k_F^2}{10}-\frac{3k_F}{4\pi}<0.6468.
$$
Indeed the overlap volume for two such balls at distance $d\le 2k_F$ is $\pi(4k_F+d)(2k_F-d)^2/12$, whose integral in $d$ is $\pi k_F^4$. For the last inequality use $3.141592653<\pi<3.141592654$ and $1.91915829<k_F<1.91915830$ by cubing. The variational principle gives the upper endpoint.

For tighter bounds the first four bisections are applied to **all** cells. The program composes the de Casteljau maps with the inverse nodal matrix over the rationals before converting their entries to intervals. For each of the 16 subcells this yields the same interpolant restricted to the subcell, with less interval overestimation. The code adds $2\cdot10^{-11}$ to the updated $Y$ coefficients there and bisects up to eight more times when their upper endpoints have mixed signs. The pair credit instead integrates $sR(s)$ against the same radial weight using its signed coefficients, without clipping or a remainder pad, by the polynomial exactness above.

### Reproduction

Run `python -I run.py` with NumPy and assertions enabled. No downloads, input files or random numbers are used. The final directed evaluation encloses the expression giving a lower bound. Its upper endpoint does not give an upper bound on the physical energy. The program takes its lower endpoint, rounds down to eight decimal places by integer division and returns this with the permitted upper endpoint. The submitted claim rounds the lower bound down further to 0.5021841 to leave room for platform variation.
