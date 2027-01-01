# Independent review of the finite planar bounds

I checked the signed split, the square-root compensation argument, the interval checker, and the conversion to finite Γ-cell energies. I used the earlier planar theorem in §1b of the dilute-gas report at `91f50ec1` and the prior square-root packet as controls. The comparison set is the 73 HEG2D rows of the frozen best-bounds CSV, Git blob `ec0a73c1bf4349ba2e0a517f56465337e74f8018`. The energy unit here is Ha per electron.

## Why the signed split works

In units of the density radius, let $n=1/\pi$, $\Omega=N/n$, and $\sum p_j=1$ exactly. For each $a>0$,

$$
\frac{\operatorname{erf}(\sqrt a\,r)}{r}
=\pi^{-1/2}\int_0^a t^{-1/2} e^{-tr^2}\,dt .
$$

The planar transform of the Gaussian is $(\pi/t)\exp(-q^2/(4t))$, giving $(2\pi/q)\operatorname{erfc}(q/(2\sqrt a))$ for $q>0$. This identity also follows in distributions by integration against test functions. Taking the signed linear combination defines $w$ with transform $2\pi E/q$ and $D=1/r-w$. Radial integration and the limit at the origin give

$$
 \widehat D(0)=2\sqrt\pi\sum_j p_j/\sqrt{a_j},\qquad
 w(0)=2\sum_j p_j\sqrt{a_j/\pi},\qquad
 c_{\rm cl}=-\sum_j p_j(\sqrt{a_j}+1/\sqrt{a_j})/\sqrt\pi .
$$

The rapidly decaying $D$ is integrable including its origin. Periodizing it, subtracting its zero mode and restoring the nonzero modes of $w$ gives the prescribed Ewald potential. Adding the regularized diagonal gives $Nc_{\rm cl}$, the distinct-pair sum of $D_{\rm per}$, the image term $N\sum_{R\ne0}D(R)/2$, and the nonnegative Fourier sum $\sum_{q\ne0}\widehat w(q)|\rho_q|^2/(2\Omega)$. **The origin estimate needs the Fourier check.** Once $E\ge0$ on the full half-line, $\widehat w$ is nonnegative and integrable in two dimensions. Fourier inversion gives $w(r)\le w(0)$ by the cosine bound. This proves the checker's use of $D(r)\ge1/r_0-w(0)$ for $r\le r_0$ even with negative coefficients. The momentum check is independent of the radial result.

With $\widehat K=W^2$, $\widehat L=q^2J$, Schur's condition $\widehat L^2\le q^2\widehat w\widehat K$ reduces to $2\pi E W^2\ge q^3J^2$. For $S_i=\sum_{j,R}K_b(r_{ij}+R)$ and $g_i=S_i^{-1/2}$, the weighted Schur estimate follows by Cauchy–Schwarz, adding the nonnegative zero mode of $\widehat K$, and bounding the real-space kernel by $K_b$. The row sum is precisely $S_i$. This uses only the checked positivity and pointwise bounds. A factorization of the signed split as a charge autocorrelation is unnecessary.

In the kinetic square with field $g_i t_i/\epsilon+\nabla_i\log(g_i)/2$, the cross derivative cancels. The remaining curvature is $\epsilon^2[-\Delta_i S_i/(8S_i)+3|\nabla_i S_i|^2/(32S_i^2)]$. Self images are constant under this derivative. The divergence gives $-\sum_{j\ne i}L_{\rm per}(r_{ij})$ because $\widehat L(0)=0$. Splitting off $T$ and symmetrizing the ordered sum uses $(g_i+g_j)/2\ge\sqrt{g_i g_j}$ with $T_{\rm per}\ge0$. The zero Fourier mode and exact diagonal then give

$$
\frac{T_0}{\Omega}(\sum_i\sqrt{g_i})^2-T_{\rm per}(0)\sum_i g_i
\ \ge\ N(nT_0-T_{\rm per}(0))-\sum_i F(S_i-1),
$$
$$
F(s)=2nT_0[1-(1+s)^{-1/4}]-T(0)[1-(1+s)^{-1/2}].
$$

Here $T_0=\widehat T(0)$. Only the positive diagonal rebate uses $T_{\rm per}(0)\ge T(0)$. The constant retains the full periodic value. Differentiating twice verifies monotonicity and concavity under $6T(0)\le5nT_0$. Thus $F(0)=0$ implies subadditivity on the positive half-line. Pair costs occur twice in the ordered sum and self-image losses have the required $N/2$ weight. The two positive parts for the Laplacian bound its combined positive part from above. The profile exponent exceeds two, sufficient for the derivatives at coincidence.

## Continuous inequalities and code checks

I reviewed `signed.cpp` (SHA-256 `97d579567c21de1e0c324e7bbd0b552056ccc468640ae7336f68b908939b5cde`) against its parent. The code takes the signed erfc coefficients directly, contracts the origin neighborhoods and removes the earlier diagnostic. I checked the following details.

- The certificate includes `make_input2d.py` with assertions enabled. I matched all generated inputs, lengths and rational coefficients to the JSON, including adjustment of the first coefficient of maximal absolute value. In `fit20`, for example, the fourth coefficient gains $14\cdot10^{-12}$. Arbitrary hand-written checker input need not satisfy the exact normalization. All numerator and denominator integers here fit the 128-bit MPFR precision.
- Binary64 basic operations expand to adjacent representable values on the correct side. The runtime verifies round-to-nearest and gradual underflow. The MPFR transcendental calls and final conversions use matching directed rounding. The power check takes all corners because $y\log x$ is bilinear in $y,\log x$. Keep assertions active and disable fast math and contraction.
- I verified the two-derivative product, inverse, square-root, exponential and erfc rules and the Gaussian Laplacians. A radial gap with subtracted positive parts is the minimum of finitely many smooth branches. Each branch dominates the gap at the endpoints and has the same upper bound on absolute second derivative obtained by summing component bounds. Subtracting $(h-l)^2 M_2/8$ from the smaller endpoint lower bound therefore controls every branch on the cell, including a switch of maximizing terms. The midpoint subdivision uses common endpoints.
- The near-origin fourth-derivative bound for $K$ follows from the polynomial $16x^2r^4-48xr^2+12$ multiplying $x^2 e^{-xr^2}$ for each Gaussian. The envelope lower bound uses $e^{-u}\ge1-u$ and $p>2$. Both curvature contributions are nonpositive below $r_0$. The Taylor domain for $K$ ends at $2^{-14}$, followed by five cells to the same binary64 $r_0$ used for the main mesh. For both origin and tail the inequality $F(s)\le(2nT_0-T(0))[1-(1+s)^{-1/2}]$ follows from the order of the two roots.
- At $r\ge14$, dividing $L+T$ by $r^2e^{-c_0r^2}$ leaves a negative constant and decreasing upper envelopes for the other terms. The erfc bounds from integration by parts are $e^{-z^2}/[\sqrt\pi(z+1/(2z))]\le\operatorname{erfc}(z)\le e^{-z^2}/(\sqrt\pi z)$ for $z>0$. Dividing the radial costs by the leading lower bound $C e^{-a_0 r^2}/r^2$ controls every other signed erfc by absolute value. With $u=(r/\tau)^p$, the check $p u-2 a_0r^2>2p+2$ persists since $p>2$ and suffices for the polynomial factors $r^2,u^2$. Likewise $(\mu-a_0)r^2>2$ controls the factors through $r^4$. Each Gaussian in $K$ decays faster than its envelope tail.
- At $q\ge45$ the leading $E,W$ are positive after subtracting absolute remainders. The lower erfc bound contributes one inverse power of $q$. The remaining Schur ratio is bounded by a constant times $q^4 e^{-\delta q^2}$, decreasing when $\delta q^2>2$. The code tests exactly this condition with $\delta=2x_J-x_E-2x_W$ for the slowest exponents.

## Independent finite arithmetic

For fixed shape, particle and spin counts and Γ twist, scale the torus by the density radius $r$. Then $f(r)=r^2 E_0(r)/N$ is the infimum of the affine expectation values of $(T+rV)/N$ on a common form domain. It is concave, including at zero. Its value at zero is the filled free-shell kinetic energy in scaled units. For any certified $\epsilon>0$, using $r=1/\epsilon^2$ spends the entire kinetic term and gives

$$
f(r)\ge r\left[c_{\rm cl}+\frac{\epsilon}{2}\left(\frac{T_0}{\pi}-T_{\rm per}(0)\right)\right].
$$

Thus a lower chord between two valid endpoints at the same shape and spin is justified over the closed interval between them. The query radius may exceed the radius of the left witness because its theorem is applied only at its own endpoint. Each recorded chord must involve a new endpoint and omit the target itself. The two witnesses at the same radius cannot form a chord with each other.

I checked the 73 rows of `baseline.csv` field by field against the specified Git blob. The instance names, shape, periodicity, Γ twist, populations, density radii, metadata identifiers and shell sums agree with the packaged metadata and registry at source pin `8f93cdc52874c5da118c520485f6ce9b5d2eda16`. I reviewed `map.py` and its imported arithmetic. For example, the triangular metric satisfies $h^2+hk+k^2\ge(h^2+k^2)/2$, giving the image exponent lower bound $d\pi N/\sqrt{3}$. The triangular reciprocal shell norm is $h^2-hk+k^2$ with kinetic factor $4\pi/(\sqrt{3}N^2)$. The square factor is $2\pi/N^2$.

Run `python3 -B finite_audit.py` from the script's folder in this research checkout. The independent calculation uses the following alternatives to the production arithmetic.

- Bound $\pi$ with the alternating series for $4[\arctan(1/2)+\arctan(1/3)]$. Use integer square-root brackets at 46 decimal places, handling each signed term on both sides. Check against the replay intervals for $c_{\rm cl}, K(0),T_0$.
- Count exact reciprocal shells by testing whether $s-h^2$ is a square or $4s-3h^2=(2k-h)^2$ with the correct parity. Fill separately by spin.
- Bound the positive image sum using a degree-230 positive Taylor denominator evaluated by Horner's rule and an exponential upper rounded upward to 35 places. For the remaining theta terms after $k=3$, use $y^{16}/(1-y^9)$ per side, valid because successive squared indices differ by at least nine.
- Compute all admissible chord values as rational slopes times distance from the left endpoint plus its value. Check the recorded endpoints maximize the result, then check the downward-rounded Ha/e value, total, gain and status exactly.

Every recorded endpoint pair and rational result in `comparison.csv` (SHA-256 `a8586e9c0c5da2fa5c9b094307c09b2aa5df15ebfe1dd80cf075a1c3538ecba5`) agrees. There are **55 strict gains and 18 retained incumbents**. The smallest positive gain is $8159/10^9$ Ha/e for the polarized 21-electron square at $r_s=75$. The largest is $1806737/3800000000$ Ha/e for the balanced 26-electron square at $r_s=5$.

## Replay and decision

On x86-64 Linux I used g++ 14.2, C++17, MPFR 4.2.2, `-fno-fast-math -ffp-contract=off`, assertions enabled, and cutoff 14. The old square-root selected witness (`-O2`) reproduced its saved log byte for byte. For the new checker (`-O3`) I regenerated all **11** exact inputs, ran the checker on each and matched all inputs and outputs byte for byte. The independent runs accepted 55 short radial cells, 7,672 main radial cells and 10,525 momentum cells in total, along with the analytic origin and tails. The control and 11 checker runs used about 604 CPU seconds combined, excluding compilation and arithmetic.

**The stated finite-cell comparison passes review.** I found no unresolved mathematical or numerical blocker. This is a source audit with independent execution of the same interval implementation and a separate implementation of the finite arithmetic. It relies on the pinned metadata, the cited previous lower endpoints where a chord uses one, and the stated arithmetic environment. It does not reprove the prior registry, establish optimality, certify a thermodynamic limit or determine crystal order.
