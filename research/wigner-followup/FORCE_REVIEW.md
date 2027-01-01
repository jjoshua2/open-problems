# Independent review of the force bound

**Verdict, 2027-01-01.** I found no necessary repair to (F1)–(F5) in [FORCE.md](FORCE.md). The finite bound uses $d>3a$ and the dilute asymptotic uses $d\to\infty$. Both use density-one scaled coordinates, the planar mean-zero periodic $1/r$ kernel with regular self energy and Hartree kinetic energy. My input is the sharp Gaussian theorem and the reduction in the [classical review](CLASSICAL.md) through equation (3). Section 5 of the classical proof is unnecessary here. This review does not establish sharpness or certify any registry entry.

## Differential estimate

One pair at separation $r$ contributes trace $r^{-3}$ and Hessian norm $2r^{-3}$. In the heat integral the absolute Hessian integrand is bounded by a constant times $(t^{1/2}+r^2t^{3/2})e^{-btr^2}$. Its integral is $O(r^{-3})$, locally summable over translates off the poles. On compact sets away from the poles this permits testing the distributional derivative against smooth functions. The background has zero derivative and a self image is invariant under moving its label. Thus the trace sums omit exactly the own images. The gradient needs no ordering convention for a conditionally convergent free-space sum.

For the simultaneous move, $g_i\cdot B_i=Q_i|B_i|^2/\sqrt{1-z_i^2}$ and $|B_i|\le Rr$ for each relevant incident pair. Along the segment, the Hessian bound grows by at most $(1-2\tau R)^{-3}$. The Taylor factor $1/2$ cancels the norm factor 2. The remaining factor 2 in (F3) is from $|B_i-B_j|^2\le2(|B_i|^2+|B_j|^2)$ summed over unordered pairs. Since $Q_i|B_i|^2=R^2Q_i^{1/3}z_i^2$, both consequences of (F3) follow. The prescribed move gives $\kappa=1/10-(2/100)(5/4)^3=39/640$.

Differentiating $v=u/\sqrt{1+|u|^2}$ produces $\sqrt{1-z^2}(I-vv^T)$. Its action on $u$ is $(1-z^2)v$, explaining $1+2(1-z^2)=3-2z^2$ in the coefficient of $\nabla Q$. The max cutoff is locally Lipschitz off the collision set. On a level set $A=H$ its weak derivative can be taken zero almost everywhere. With $|\nabla A|\le3A^{4/3}$ the diagonal derivative norm is bounded by $2+3R$. Removing disks around the finitely many poles in the tagged torus gives vanishing boundary flux even for a bounded field. Fubini gives the diagonal weak identity on configuration space. No mixed-coordinate derivative is needed.

Writing $s=\sqrt{1-z^2}$, the loss factor $1/(1+s)+2s$ increases up to $5/2$ on $[0,1]$. The trace bound $v^TMv\le 2Az^2$ now yields (F4). Smooth approximation in $H^1$ suffices in the integration by parts formula because the field and its divergence are bounded. The ensuing Cauchy–Schwarz inequality extends to the joint sum over labels, spin and mixture weights. Applying (F3) then gives exactly (F5). For the comparison-free version with $d>2$, the isolated-site unit disks are disjoint, and $H=1/8$ gives the stated factors $2$ and $8$ inside the square roots.

## Finite constant

The layer integral of $4r/d+4r^2/d^2$ against $3r^{-4}dr$ from $d$ is $18/d^3$. For retained density $p>0$ the rescaling by $\sqrt p$ gives a factor $p^{3/2}$ on returning to original distances. The average over all labels adds another $p$. Own images subtract $pS$, where $S$ is independent of the label. At $p=0$ the retained contribution is zero. Using $p^{5/2}\ge1-(5/2)(1-p)$ and $-pS\ge-S$ gives the stated inequality.

With $H=36$, $(8.5-.55)/36>11/50$ and $1-5\cdot9/72=3/8$. The linear divergence loss on $A>H$ is paid by $6(z-1/4)^2\ge0$. The residual coefficient is $(17/2)/(\kappa\,36^{1/3})<43$. In the basis $(\sqrt{\mathcal D},\sqrt{K/(2\ell)})$ the symmetric matrix has diagonal $(43,0)$ and off-diagonal $\sqrt{2\ell/(36\kappa)}$. Its largest eigenvalue gives the denominator of (F1). Replacing $\sqrt\pi$ by $1.78$ gives a strictly positive margin $3898/26325$ in the squared comparison with $22/9$ for $\sqrt{r_s}\ge25$. Hence the stated finite $0.09/\sqrt{r_s}$ bound holds in scaled units.

## Asymptotic constant

On a subsequence of bounded $\sqrt\ell\,\delta$, $\mathcal D\to0$. For $l=L/N$ the discrepancy on a fixed compact interval is bounded by a constant times $l+\sqrt l$. Equation (2) controls the weighted expectation of $l$ there. Cauchy–Schwarz controls $\sqrt l$. Writing $Y_i$ for the truncated integral, the key clipping step is pointwise,
$\min(A_i,T)\ge T_J-S-|Y_i-T_J|$,
since $Y_i\le A_i+S$ and $T_J\le T$. Taking limits at fixed interval and then exhausting the positive axis gives saturation of the expected clipped trace. This requires no uniform upper bound on the full inverse-cube moments.

At fixed admissible $R,\tau$, the two error terms in (F4) vanish by (F3) and Cauchy–Schwarz. Consequently $\liminf\mathcal D K\ge\kappa T/4$. Taking $\tau=1/4$ and sending $R$ to zero **after** this limit gives $\kappa\to1/8$. The arithmetic–geometric mean bound $\sqrt\ell\,\delta\ge\sqrt{2\mathcal D K}$ gives (F2). Restriction to a subsequence approaching the liminf is sufficient. A diagonal sequence approximating the inner square-box liminf with scaled errors tending to zero gives the iterated result.

## Reproduction and an independent lattice sum

I replayed [quantum_check.py](quantum_check.py) with Python 3.12.16 and mpmath 1.3.0. The force checks pass, including both clipping branches, 36 numerical divergence probes and six simultaneous moves. These finite free-pair probes test the local algebra. The periodic and weak-derivative arguments above are analytic.

I also used a circular cutoff $m^2+mn+n^2\le1600$ and disjoint disks of radius $a/2$ centered beyond $40a$. For any point in such a disk, $|p|^{-3}\le(|x|-a/2)^{-3}$. Integrating over $|x|>39.5a$ and dividing by the disk area gives a tail at most $8a^{-3}(1/39+1/(4\cdot39^2))$. The norm form is at least $(m^2+n^2)/2$. The following integer and rational calculation uses $(a^{-3}q^{-3/2})^4=27/(64q^6)$.

```python
from fractions import Fraction as F
from math import isqrt
q = [m*m+m*n+n*n for m in range(-56, 57) for n in range(-56, 57)
     if 0 < m*m+m*n+n*n <= 1600]
s = 10**12
lo = sum(isqrt(isqrt(27*s**4//(64*k**6))) for k in q)
a3 = F(isqrt(isqrt(27*s**4//64))+1, s)
tail = 8*a3*(F(1,39)+F(1,4*39**2))
assert (len(q), lo) == (5814, 8746700913876)
assert F(lo+len(q),s)+tail < F(891308,100000)
assert F(87467,10000)**2 > (4*F(313,1000))**4*F(22,7)**3
```

Thus $8.746700913876\le T<8.913080$. In particular the lower coefficient $\sqrt T/(4\pi^{3/4})$ exceeds $0.313$ in Ha/e multiplying $r_s^{-3/2}$ in the liminf. This last numerical consequence has no specified finite onset.
