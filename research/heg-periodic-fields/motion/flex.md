# Local amplitude and backflow solve for Cross

**Research only.** [flex.py](flex.py) trains on the pinned state of one polarized family at one size and density. The Fourier weights, scalar cap, occupied orbitals, spin sector and final twists stay fixed. It emits standard day models. Fresh energy measurements must include translation projection for the crystal. The solve does not measure the final energy.

## Running it

Start in research/heg-periodic-fields with the existing grid build (including scalar and capped scalar kernels and the Gram library) and the direct banks from [direct.py](direct.py). Source [env.sh](env.sh) for four CPU threads, single-threaded BLAS and the research imports. For one gas solve using X0–2 only,

~~~bash
source motion/env.sh
research_cpu motion/flex.py mxGflex \
  mxG128r31X010 mxG128r31X011 mxG128r31X110 mxG128r31X111 \
  mxG128r31X210 mxG128r31X211 \
  --stride 36 --amp-tag mxGamp --half-tag mxGhalf
~~~

Replace mxG with mxC for the crystal. For a syntax and derivative smoke test use only the first two banks and stride 512 with separate output names. The Python entry point is

~~~python
from flex import train
model = train(tag, keys, stride=None, rate=.65, limit=.14, amp_tag=None,
              half_tag=None, ridge=.04, cutoff=6.)
~~~

Supply alternating final twist 10 and 11 bank names. The same interface works with 64 and its own matching parent. The default stride aims for about 16,500 total training points, evenly spaced within each chain. Stride 36 on six 12 × 8192 banks retains 16,416 positions. Jobs are weighted equally. The [plan](plan.md) reserves X3–5. Only pass direct day banks with regular pinned draws. The kinetic guide has a different sampling law.

The solve takes two native mode-0 evaluations per tangent per selected position, with 37 scalar columns and 10 or 11 spatial columns. There is no dense Fourier solve. Budget roughly 5–20 minutes for four CPU threads at 128 as a planning estimate, conditional on host load. The older [G solve](../day/data/gridG128r31D.json) used 232 seconds for 9,216 points with different columns and resource allocation. Inspect recorded seconds and peak KiB on this machine.

## Tangents and short-distance constraints

Use scaled Cartesian coordinates and $K=5\times10^5/(Nr_s^2)$ in µHa/e. Let $\psi$ be the signed pinned trial, $g=\nabla\log|\psi|$, $q=g\cdot g$, $O_j=\partial_{\theta_j}\log|\psi|$. Recover $Kq=E_{\rm pin}-(E_{\rm proj}-T_{\rm proj})-B_{\rm pin}$ from the saved rows and check against explicit derivatives on a subset. Center $O$ and pinned local energy $E_L$ within each job.

Use the scalar indices in [joint2.py](../day/joint2.py). Only the sum of the two radial pair channels enters a polarized state. Change the first channel and freeze the duplicate. Tie the two polynomial backflow channels. The [dipole kernel](../exchange/dipole.h) labels the row halves separately even for this polarized state. Before evaluation, check that slots 24–28, 32–38, 47–51, 55–61 and 65–71 (zero-based, inclusive) vanish in the parent, bank and proposed parameters. These are the row-dependent pair, dipole and quadrupole residuals. Any surviving term can spoil permutation symmetry.

For gate input $v=c+\sum_j p_jF_j$ and log term $h(v)$, change the intercept by $-\sum_j\delta p_j\langle h'F_j\rangle/\langle h'\rangle$ when the denominator is appreciable. This centers each latent perturbation in the slope-weighted ensemble before damping. Both derivatives are already among the scalar columns. Free intercept directions remain available. Constant log shifts disappear under centering.

The spatial basis includes the crystal Gaussian precision, the three native smooth radial fields and seven combinations of the existing degree-seven polynomial in [tri_fields.h](../competition/tri_fields.h). For $t=r/r_c<1$, use the shapes $(1-t)^3B_j^7(t)$ for $j=2,\ldots,7$ and $(1-t)^3[B_0^7(t)+(10/7)B_1^7(t)]$, normalized to unit peak on a mesh. Here $B_j^7$ are Bernstein polynomials. Each variation leaves the multiplier's origin slope unchanged. In native coordinates $r_c\delta p_{74}=3\delta p_{73}$. This does not repair a preexisting cusp error.

With parameter shifts $\pm h$, differentiate the signed ratios $R_\pm=\psi_{\theta\pm h}/\psi_\theta$ by central differences. The gradient of a ratio is $R_\pm(g_\pm-g)$. This also handles a sign change across the finite step. Common Fourier factors cancel. For a scalar tangent use central differences of the log and its gradient directly.

The audit selects six positions by rank within each of two score bands across the job, 5–20% and 90–98% of $q$. Each raw column at its native step ($2\times10^{-5}$ scalar or $3\times10^{-6}$ spatial) is compared with a half step. A second check combines these columns in a fixed random direction for each block and compares the result to a full native signed difference at $2\times10^{-6}$. Both checks require maximum absolute discrepancies divided by one plus the absolute reference below $3\times10^{-4}$. The reference is the half step or the full native directional derivative, respectively. Neither band certifies the most extreme node encounters.

## Finite training proxy

For exact pinned sampling the energy derivative is $2b_j=2\langle(E_L-\bar E_L)(O_j-\bar O_j)\rangle$. A smooth scalar log change $u$ gives the exact pinned energy $\langle e^{2u}(E_L+K|\nabla u|^2)\rangle/\langle e^{2u}\rangle$ by integration by parts. This motivates the positive gradient price for smooth directions. It omits curvature terms from reweighting.

At a generic simple node a moving-node tangent diverges as inverse distance, and its gradient as inverse distance squared. Set $y=\min(1,cN/q)$ with default $c=6$. For spatial columns only, multiply the centered energy–tangent product by $f(y)=9y-15y^2+7y^3$ and the gradient column by $y$. The default loss proxy is

$$
2 b_{\rm reg}^T d + d^T G d,\qquad
G_{ij}=K\langle D_i\cdot D_j\rangle,\quad
D_i=\nabla O_i\ \text{(scalar)},\quad D_i=y\nabla O_i\ \text{(spatial)}.
$$

The metric multiplier $y$ only attenuates. The force window can **amplify** a sample because $f(y)-1=(y-1)^2(7y-1)$. It exceeds one for $1/7<y<1$, peaks at $81/49$ for $y=3/7$, and suppresses contributions for $y<1/7$. The report separates the fraction with a tapered metric from the fractions with amplified and suppressed force, and records the largest sampled window value.

Both regularized terms stay finite at an isolated linear zero. In the locally flat model $q\simeq 1/s^2$ at distance $s$, and $\int_0^1 f(x^2)\,dx=1$ preserves the leading constant normal integral of the force inside the cutoff. The bulk score, nodal curvature and multiple zeros can bias this approximation. The spatial price is a heuristic. The report repeats the solve at twice the cutoff and retains the unmodified force and metric diagonals.

## Schur solve and noise

The kinetic matrix gets a weak squared parameter penalty, gate centering, diagonal normalization and a ridge of .04 for scalar coordinates and .08 for spatial coordinates. In this coordinate system write its blocks as $A,B,B^T,D$. The transformation

$$
Q=\begin{pmatrix} A^{-1/2}&-A^{-1}B S^{-1/2}\\0&S^{-1/2}\end{pmatrix},
\qquad S=D-B^TA^{-1}B
$$

whitens the damped price. Map Q back through scaling and gate centering. The second block includes the compensating scalar response. The amplitude-only control retains the first block alone.

Recenter both ordinary means on every chain deletion. Write $x=O-\bar O$, $e=E_L-\bar E_L$ on the full job, and let $A_i$ denote the average over all chains except chain $i$. For a force window $f$ (one on scalar columns), the deleted force is exactly

$$
b_{-i}=A_i(fxe)-A_i(x)A_i(fe)-A_i(e)A_i(fx)+A_i(x)A_i(e)A_i(f).
$$

Ordinary centering is essential because the window multiplies the centered product. The force rows returned for a job with $m$ chains are $b-(m-1)(b_{-i}-\overline{b_{-i}})$. Their average is the full force $b$ and their sample covariance divided by $m$ equals the recentered jackknife covariance. Sum job covariances with squared job weights. The noise estimate conditions on the empirical metric and its whitening.

For each block separately let $h=Q^Tb_{\rm reg}$, with $U$ the force covariance transformed by the same $Q$. For block dimension $k$, put $v={\rm tr}(U)/k$, $\tau^2=\max(\|h\|^2/k-v,v/4,10^{-16})$. Use

$$
d=-Q\,[(\tau^2+v/2)I+U/2]^{-1}\tau^2 h .
$$

This is a regularized signal estimate with a small exploratory floor. Sum both steps, apply the rate, and limit log-change standard deviation, radial multiplier, radial Jacobian, offsets and precision. The half step halves the final joint perturbation. The scalar control has its own trust limit.

## Reading the output

Models go to day/data/TAG.json and the diagnostic report to motion/data/TAGFlex.json. The training proxy pred uses the regularized force and price. Compare predDouble, predRawForce, per-job values and cutoffAlignment. The linearSE and fixedOperatorOptimism fields condition on an already chosen direction or operator and exclude selection uncertainty. The small probes include high-score samples deliberately. Their one-sided weight tails, sign changes and nonlinear log errors are stress checks only.

Each side of a split recomputes its own force, deleted-chain covariance, gate centering, metric and solve. The main split compares chain indices modulo four in groups {0,3} and {1,2}, balancing both starts and Langevin step sizes for the planned 12 chains. The starts check compares even with odd indices. The steps check compares {0,1} with {2,3}, which separates the scales in [crowded-start Langevin](../grid/mala.py) and is a generic partition for HMC. These three checks reuse the same chains. For each unscaled trial direction $d$, oppositeLinear gives $-2b^Td$ evaluated on the other half, oppositeSE its conditional force error, and oppositePrice the other half's $d^TGd$. Use their difference as a proxy only. The pooled metric is used to describe alignment after fitting each half.

Before interpretation, stress crowded starts and compare fresh direct chains or a signed two-sided bridge where nodes move. Compare against both the unchanged parent and the amplitude-only step. A sign change on an old sample can demonstrate node motion. Zero observed changes cannot establish identical nodes. Keep subsequent Fourier refits and all reported absolute errors separate.
