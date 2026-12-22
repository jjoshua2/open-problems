# Computing a total-spin-zero trial without summing spin configurations

[Results](README.md) · [One step](singlet.cpp) · [Four steps](deep.py) · [Angle transport](angle.cpp) · [Density transfer](window.py)

Use scaled coordinates and $K=5\times10^5/(N r_s^2)$ in microhartrees per electron. Start with a real, completely antisymmetric polarized spatial trial $F$. Choose a periodic permutation-equivariant displacement and write $y_i=x_i+u_i$, $\theta_i=q\cdot y_i$. The spin function at fixed positions is

$$
B=P_0\bigotimes_i (\cos(\theta_i/2),\sin(\theta_i/2))^T,
\quad P_0=\int_{SU(2)} dR\ R^{\otimes N}.
$$

The product with $F$ is fermionic under simultaneous coordinate and spin exchange. The Haar average projects onto all copies of the singlet. A common translation rotates all spinors together and leaves $B$ invariant. When one coordinate wraps, the half-angle gives a minus sign for an odd winding of $q$. We use the second reciprocal vector. **At 128 this exchanges twists 10 and 11.** Individual paired costs use different boundary conditions. Their arithmetic mean compares the same two twists. At 64 the resulting 11 and original 10 sectors are related by a lattice rotation of the equilateral cell. Neither this construction nor simply lowering the total spin component requires a new determinant evaluation. Every spatial zero of $F$ survives, which restricts how much the state can improve.

Write $W=B^\dagger B$, $D_{i\alpha}=\partial_\alpha\theta_i$ and $T=\sum_\alpha\|\partial_\alpha B\|^2$. Expanding the kinetic form and integrating the cross term by parts gives an exact identity, even for an imperfect parent,

$$
E[FB]=\frac{\langle W E_L[F]+K T\rangle_{F^2}}{\langle W\rangle_{F^2}}.
$$

For a simultaneous amplitude change $F\to e^uF$, weight both numerator and denominator by $e^{2u}$, rescale the parent kinetic and potential by $(32/r_s)^2$ and $32/r_s$, and add $K(W|\nabla u|^2+\nabla W\cdot\nabla u)$ to the numerator integrand. Dropping the last term would introduce a bias. The density path uses the earlier cusp and square-root pair transport. The displacement stays fixed.

## Reduction to a sphere

Parametrize the rotation by a unit quaternion $R=aI+i(b\sigma_x+c\sigma_y+d\sigma_z)$. First integrate over $c$. For the norm the common factor is $m_N=\mathbb E(1-c^2)^{N/2}$. The only remaining terms with $c$ have relative factor $\mathbb E[c^2(1-c^2)^{(N-2)/2}]/m_N=1/(N+1)=\beta$. Use unit sphere coordinates $(a,b,d)$ after this reduction. Set

$$
A_i=a+i(b\sin\theta_i+d\cos\theta_i),\quad
p_i=1/A_i,\quad v_i=p_i(b\cos\theta_i-d\sin\theta_i),\quad L=\prod_i A_i.
$$

The weight integrand is $m_N L$. For the derivative, a derivative on each side at the same site replaces $A_i$ with $A_i^*/4$. At distinct sites the symmetrized numerator is $-(\beta+v_iv_j A_i A_j)/4$. Combining both cases gives the kinetic integrand

$$
\frac{m_N L}{4}\left[(1+\beta)\sum_i p_i^2(DD^T)_{ii}
-\beta p^T DD^T p-v^T DD^T v\right].
$$

Take the real part after summing. The transposes inside the bracket are bilinear. Global-spin invariance gives $\langle\sigma_i^z\sigma_j^z\rangle=\langle\boldsymbol\sigma_i\cdot\boldsymbol\sigma_j\rangle/3$. For distinct sites, use $2P_{ij}-I$ for the dot product. The two-site minor in the exchange matrix element is $\sin^2((\theta_i-\theta_j)/2)$ by $\det R=1$. Thus the relative integrand for this dot product is $1-(1+\beta)p_i p_j(1-\cos(\theta_i-\theta_j))$. Use 3 for equal sites. This yields the normalized longitudinal peak $S_s(q)/N$, and $S_s(0)=0$ is a sensitive cancellation check.

[Explicit eight-spin enumeration](data/singletCheck.json) uses the null space of the spin raising map at zero magnetization. Norm error was below $10^{-15}$ and derivative norm error below $3\times10^{-13}$. The production sphere rule uses 16 Gauss nodes near the pole and 12 azimuths modulo conjugation. Compare against polynomial-exact quadrature on a subset using $N/4+1$ Gauss-Jacobi nodes in $a^2$ for these sizes, and $N/2+1$ azimuths. In the original polynomial expression products have degree at most $N$, with no actual poles. Only four configurations per bank were used for the deep quadrature audit. The dense algorithm also reproduces the single-step sparse one. See [64](data/deepFM32.json), [128 from 10](data/deepLFM0.json), [128 from 11](data/deepLFM1.json). A more efficient production version should contract the two vectors through successive sparse Jacobians directly.

## Why a very small spin cost can occur

For $S=N/2-1$, start in the one-down-spin space with coefficients $z_i=e^{iqx_i}$ and remove the uniform vector $P=I-11^T/N$. The result is annihilated by $S^+$, and lowering it to $S_z=0$ leaves the energy unchanged. The norm is $N-S_c(q)$, using the instantaneous $S_c=|\rho|^2/N$. The derivative norm is $(N-1)q^2$. Thus

$$
E_1-E_F=\frac{K(N-1)q^2-\operatorname{cov}(E_L,S_c(q))}{N-\langle S_c(q)\rangle}.
$$

For two deviations at total momentum zero, use unordered edge weights $\cos(q\cdot(x_i-x_j))$. If $C$ is the vertex by edge incidence matrix, remove $C^T(CC^T)^{-1}C$ from the identity. This projects onto the kernel of $S^+$ since each raised coefficient sums incident edges. $CC^T=(N-2)I+11^T$ gives [linear-time contractions](magnon.py). On eight spins both $S^2$ residuals are below $10^{-13}$. The one-step motion uses [five projected tangents](spinwave.cpp) and [a small Ritz solve](motion.py). These near-saturated states are controls for total spin. Their small costs do not answer the singlet question.

For the singlet the spinor winding involves all particles. Before projection the gradient cost is $K\|D\|_F^2/4$. With fixed cell shape in 2D the bare one-deviation cost therefore scales as $N^{-2}$ per particle, whereas the bare winding costs $N^{-1}$ at fixed density. This is kinematic. The interaction-dependent covariance and the optimal flow are measured separately.

## Independent four-step test

[Enumeration](brute.py) constructs the rank-14 singlet projector in the 70-dimensional balanced basis of eight spins. It calculates the four coordinate maps independently in NumPy and differentiates the **projected amplitudes** numerically. Comparing to the angle-Jacobian and sphere implementation gave absolute discrepancies of $1.91\times10^{-17}$ in the norm, $1.31\times10^{-12}$ in the squared gradient norm and $2.33\times10^{-18}$ in the unnormalized longitudinal spin observable. The largest raising-operator residual was $4.86\times10^{-17}$. See [numbers](data/brute.json).
