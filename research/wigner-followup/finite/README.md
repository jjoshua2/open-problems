# Finite planar lower certificates with a signed Coulomb split

January 1, 2027. The method improves **55 of 73** active HEG2D lower bounds at [a5688c04](https://github.com/jjoshua2/open-problems/blob/a5688c044124699d068d2f791f9af3341cdb6da6/BEST_CERTIFIED_LOWER_BOUNDS.csv), by 8.159 to 475.4572 microhartree per electron (range rounded outward). [All comparisons](comparison.csv) include 18 misses. The largest absolute gain is at square 26, spins 13+13, $r_s=5$. The floor rises from $-8820733/47500000$ to $-37044837/200000000$ Ha/e. Every win is a lower bound for a finite periodic Hamiltonian. None establishes an attainable trial energy, exact rounding, a QMBL record or a phase.

**Provenance.** This builds on Claude's [field and Schur argument](https://github.com/jjoshua2/open-problems/blob/91f50ec17ea2315b3e6af7961b5e834ef0c06a39/research/proved-bounds/dilute-gas/REPORT.md), the [strict 2D transfer](../../certified-heg2d-zpf-strict-transfer45/qmbl_zpf_strict2d_transfer45.tar.gz), [square-root compensation and checker](../../certified-heg2d-zpf-sqrt-compensation/README.md) and existing density chords. Earlier proven endpoints are credited by key in [baseline.csv](baseline.csv) taken from Git blob `ec0a73c1bf4349ba2e0a517f56465337e74f8018`. The changes free the short-range coefficients from the earlier Gaussian product, optimize them jointly with the field using tangent cuts, check the signed transform everywhere, and use intermediate densities as anchors. There is no dependency on triangular minimization, global crystallization or a harmonic approximation.

## Finite theorem and normalization

Scale physical lengths by $r_s$ (different from the density-one scaling of [FORCE](../FORCE.md)). The area is $\Omega=\pi N$, density $n=1/\pi$, and in Hartrees the Hamiltonian is $\mathcal T/r_s^2+V/r_s$, with $\mathcal T=-\sum_i\Delta_i/2$. Use angular frequencies $q$ and Fourier convention $e^{-iq\cdot x}$, writing $q$ also for the norm. Put

$$
 D(r)=\sum_i p_i\,{\rm erfc}(\sqrt{a_i}r)/r,\qquad
 E(q)=\sum_i p_i\,{\rm erfc}(q/(2\sqrt{a_i})),\qquad \sum_i p_i=1.
$$

For $w=1/r-D$, $\widehat w=2\pi E/q$ for $q>0$,
$w(0)=2\sum p_i\sqrt{a_i/\pi}$ and $\widehat D(0)=2\sqrt\pi\sum p_i/\sqrt{a_i}$. Indeed $\mathrm{erf}(\sqrt a r)/r=(2/\sqrt\pi)\int_0^{\sqrt a}e^{-s^2r^2}ds$ and the planar Gaussian transform is $\pi e^{-q^2/(4s^2)}/s^2$. Signed linearity is valid for the finite sums. Positivity of $E$ must be proved separately. It implies $w(r)\le w(0)$ by the integrable nonnegative Fourier density, also used near the origin.

Write $\rho_q=\sum_i e^{-iq\cdot x_i}$. Removing the zero mode of $D$ and taking the regular self value after subtracting $1/r$ gives exactly

$$
 V=N c_{\rm cl}+\tfrac12\sum_{i,j,R}' D(|x_i-x_j+R|)
       +\frac1{2\Omega}\sum_{q\ne0}\widehat w(q)|\rho_q|^2,\qquad
 c_{\rm cl}=-\sum_i p_i(\sqrt{a_i}+1/\sqrt{a_i})/\sqrt\pi .
$$

Here $R$ runs over periods, the prime removes only $i=j,R=0$, and the constant is $-w(0)/2-n\widehat D(0)/2$.

With the rational coefficients in each `.in` set
$W=\sum o_j e^{-q^2/(4b_j)}$, $J=\sum l_j e^{-q^2/(4c_j)}$,
$\widehat K=W^2$, $\widehat L=q^2 J$, $T(r)=\sum t_j d_j e^{-d_jr^2}/\pi$, $T_0=\sum t_j$, $t_j\ge0$. Write $U=(1-\eta)e^{-(r/\tau)^p}+\eta e^{-\mu r^2}$ with $p>2$, $g=(1+U)^{-1/2}$ and

$$
 F(s)=2nT_0[1-(1+s)^{-1/4}]-T(0)[1-(1+s)^{-1/2}].
$$

The obligations are $E>0$, $2\pi E W^2\ge q^3 J^2$, $|K|\le U$, $T(0)\le5nT_0/6$, and, at all $r>0$,

$$
 D\ge\epsilon F(U)+\epsilon g(L+T)^+
 +\frac{\epsilon^2}{4}\frac{(\Delta U)^+}{1+U}.\tag{10}
$$

Here $\epsilon>0$. Replacing the last numerator by the sum of the positive parts of the two Laplacians suffices. The sign condition gives $F'\ge0$, $F''\le0$ by differentiation, and $F(0)=0$. Thus $F$ is nonnegative and subadditive.

## Paying for the field

Write $S_i=\sum_{j,R}U(|x_i-x_j+R|)$, $g_i=S_i^{-1/2}$, and

$$
 v_i=\Omega^{-1}\sum_{q\ne0} i q\, J(q)e^{iq\cdot x_i}\rho_q .
$$

The field is real, its own summand cancels by oddness, and $\mathrm{div}_i v_i=-\sum_{j\ne i} L_{\rm per}(x_i-x_j)$ since $\widehat L(0)=0$. For $Y=\sum_i g_i^2|v_i|^2$, $y_i=g_iv_i$, Cauchy–Schwarz on $\sum_i g_i y_i\cdot v_i$ and $q^2J^2\le\widehat w W^2$ give

$$
 Y^2\le \left(\Omega^{-1}\sum_{q\ne0}\widehat w|\rho_q|^2\right)
 \sum_{ij}g_i g_j y_i\cdot y_j K_{\rm per}(x_i-x_j).
$$

We added a nonnegative zero mode to the second factor. By $|K|\le U$ and $2ab\le a^2+b^2$ it is at most $\sum_i S_i g_i^2|y_i|^2=Y$. Thus the long-range energy pays for $Y/2$.

Complete the kinetic square with $A_i=g_iv_i/\epsilon+\nabla_i\log(g_i)/2$. Expanding $\sum_i\|(\nabla_i+A_i)\psi\|^2\ge0$ gives in quadratic forms

$$
 \epsilon^2\mathcal T\ge
 \frac\epsilon2\sum_i g_i\,\mathrm{div}_i v_i-\frac Y2+
 \epsilon^2\sum_i\left[-\frac{\Delta_i S_i}{8S_i}+
 \frac{3|\nabla_i S_i|^2}{32 S_i^2}\right].
$$

The fields have the required derivatives because $p>2$ and $S_i\ge1$. The negative Laplacian cost at each off-label image is bounded using $S_i\ge1+U(r)$. The inequality $-L\ge T-(L+T)^+$ and $g_i\le g(r)$ charge the positive part in (10). For the remaining $T$ term, symmetrize and use $(g_i+g_j)/2\ge\sqrt{g_i g_j}$. Positivity of both $T$ and its Fourier transform gives

$$
 \sum_{i\ne j} g_i T_{\rm per}(x_i-x_j)
 \ge (T_0/\Omega)(\sum_i\sqrt{g_i})^2-T_{\rm per}(0)\sum_i g_i
 \ge N(nT_0-T_{\rm per}(0))-\sum_i F(S_i-1).
$$

Expand the square around $N$, discard its nonnegative quadratic remainder, and use $T_{\rm per}(0)\ge T(0)$ only on the positive deficit term. Subadditivity splits the losses across every primed image. Equation (10) now pays all costs, including self images, since its other terms are nonnegative. Consequently whenever $r_s\epsilon^2\le1$,

$$
 E_0/N\ge C/r_s+(1-r_s\epsilon^2)K_F/r_s^2,\quad
 C=c_{\rm cl}+\tfrac\epsilon2(nT_0-T_{\rm per}(0)).
$$

Here $K_F$ is the least kinetic energy per electron at $r_s=1$ in the stated spin sector. No residual kinetic energy is needed at the equality endpoint.

## Density transfer

Fix particle and spin counts, shape, periodic boundary conditions and Gamma twist. The function $f(r)=r^2 E_0(r)/N$ is the infimum of affine functions of $r$ in the common scaled space, with $f(0)=K_F$ by free shell filling. It is concave. Each rational $\epsilon$ supplies a point $r=1/\epsilon^2$ with $f(r)\ge r C$. Use chords between two distinct anchors bracketing the target, requiring at least one new anchor and excluding the target's own old value. A label beginning `HEG2D/` in [comparison.csv](comparison.csv) uses that **frozen** certified lower endpoint, `free` means zero, and all other labels name witness files. These chord inputs are never taken from the updated ledger. Nominal fit names identify the parent kernel, not the density used for a bound.

[map.py](map.py) uses [pinned metadata](../../certified-heg2d-smear/metadata.json) and the earlier [free shell routines](../../wigner-gaussian/floors.py). For each spin fill the lowest integer norms $i^2+j^2$ on squares or $i^2-ij+j^2$ on triangular tori. Multiply the combined sum by $2\pi/N^2$ or $4\pi/(\sqrt3 N^2)$ respectively. The image sum uses $|R_{ij}|^2\ge\pi N(i^2+j^2)/b$ with $b=1$ or $\sqrt3$. For each Gaussian take $y\ge e^{-d\pi N/b}$ by inverting the positive degree-100 exponential sum on a lower argument capped at 50 and rounding up to $10^{-18}$. The two-dimensional factor is bounded above by $(1+2y+2y^4+2y^9/(1-y))^2$. Machin series brackets and integer square roots handle the signs in $c_{\rm cl}$. New anchor ordinates are rounded down on the $10^{-12}$ grid and the final physical value on the $10^{-9}$ grid before multiplying by $N$ for storage.

## Reproduction

From this directory with Python 3.12, g++ 14.2, GMP headers and MPFR 4.2.2 on x86-64 Linux, run

```sh
sh replay.sh
python3 -B finite_audit.py
```

[replay.sh](replay.sh) recompiles the checker with assertions and strict floating-point settings, rebuilds the exact inputs and compares full logs. [make_input2d.py](make_input2d.py) enforces the exact sum rule by changing the largest absolute coefficient to one minus all others. The C++ parser alone does not enforce that rule. The proof requires this step and the complete interval run before mapping. [Independent review](FINITE_REVIEW.md) details the interval arithmetic, analytic tails, previous control and alternate rational implementation.

[Search notes](search/README.md) distinguish floating-point proposals from the verified inputs. No optimization convergence, fitted residual or sample error is used to prove (10).
