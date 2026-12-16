# What transfers between square and triangular electron gases?

[Square price model](ARC.md) · [Triangular sampler](cell26.py) · [Transported state](cell_state.py) · [Paired results](cell/tri42_results.json) · [Replay](replay_cell.sh)

**The square energy equations survived their first change of cell. The small optimized corrections were much less portable.** At 26 electrons the square model predicted the triangular spectral–radial interaction to .447 µHa per electron mean absolute error, including its change of sign. Copying the angular correction back to the square produced a substantial penalty. The geometry of a periodic distance function is part of this problem.

All results are internal VMC tests. Energies are µHa per electron, savings are reference minus candidate and uncertainty is one estimated sampling SE. Compare differences within one cell, since changing the periodic cell changes the finite Hamiltonian. This study does not establish the ground-state phase, a new leaderboard score or arbitrary-size transfer.

## Why use 26 here?

Keep the original 13+13 spin population, Γ twist, area and density. Both tori fill a complete Fermi sea of 13 orbitals per spin. The square counts are 1+4+4+4 and triangular counts 1+6+6. This isolates cell geometry better than moving directly to the listed polarized triangular 16 target, where filling an even number at Γ also requires a different orbital treatment. The electrons move continuously. A triangular simulation cell does not enforce crystalline order.

Triangular Wigner order is physically relevant in the low-density electron gas, see [Drummond and Needs](https://doi.org/10.1103/PhysRevLett.102.126402). For the importance of reconciling local radial symmetry and periodic space-group symmetry see [Whitehead, Michael and Conduit](https://arxiv.org/abs/1607.05921). The tests below concern the particular neural checkpoint and analytic transport in this repository.

## The geometry change

For $L=r_s\sqrt{\pi N}$, the cell rows are $L A$ with $A=I$ or

$$
A=(3/4)^{-1/4}\begin{pmatrix}1&0\\1/2&\sqrt{3}/2\end{pmatrix}.
$$

Internal positions are Cartesian in units of L. The reciprocal vectors without $2\pi$ are integer rows times $A^{-T}$. Use all shortest reciprocal directions with one representative of each opposite pair. For this half-star S of cardinality k and common length g, set $b=2/(kg^2)$. Then $b\sum_{G\in S}GG^T=I$. For a separation x the periodic features are

$$
z=\frac{26b}{\pi}\sum_G\sin^2(\pi G\cdot x),\qquad
v=\frac{b}{2\pi}\sum_G G\sin(2\pi G\cdot x).
$$

The small-distance limits are $26\pi |x|^2$ and $x$. The neural input uses $z/\pi$ as in the original checkpoint. The input pair correction uses z. The radial Jastrow and backflow polynomials keep their physical cutoff $L/2$. The sampler checks adjacent image rows, while the differentiable implementation independently finds the nearest of nine images. Componentwise rounding alone would fail on the oblique cell.

We retained the square 50 checkpoint, its [density and cusp rule](arc_density.py), displacement cap, frozen network, spectral factors and radial coefficients. The spin and charge shell coefficients and sampler charge shifts use monotone piecewise cubic interpolation in reciprocal length through the eight square shells with zero at radius 4. This last boundary condition is a modeling choice. Both real and reciprocal Ewald sums, image displacements and the orbital set change with A. All map derivatives and kinetic energies use Cartesian coordinates. No fit on triangular energies enters the first test.

## Predictions frozen before sampling

[Registration](cell/tri42.md) · [Commit 9e37864](https://github.com/jjoshua2/open-problems/commit/9e37864a9ead427bf7be9455e759d579a393fa55) · [Original numerical forecasts](arc/metric_lock.json)

At $r_s=42$, we kept all nine square predictions. Two 10 by 10 kinetic matrices measured at 16 and 20 on earlier square 50 draws supply the metric at length m. In the notation of [ARC](ARC.md), $t=(m-16)/4$ and

$$
G_m=G_{16}^{1/2}(G_{16}^{-1/2}G_{20}G_{16}^{-1/2})^t G_{16}^{1/2}.
$$

For density-scaled spectral and radial coefficient changes x and y, predict the interaction by $-2x^T G_m y$. Approximate the joint saving by $\|x+y\|_{G_m}^2$ under local stationarity of the corrected state. Individual savings subtract the squared norm of the omitted component. These savings use the previous amplitude extended to the same length as reference.

| Mean absolute error | Square | Triangle | Triangle frozen metric | Triangle linear metric | Locked limit |
|---|---:|---:|---:|---:|---:|
| Interaction | .228 | .447 | .861 | .726 | 1 and beat both |
| Combined | .521 | 1.766 | 5.175 | 3.459 | 2 |
| Spectral | 1.646 | 1.710 | 4.248 | 3.216 | 2 |
| Pair | 1.471 | .452 | 1.798 | .919 | 2 |

All 36 matched triangular contrasts passed the sampling checks. Each column represents nine correlated estimates from one ensemble. Tolerances apply to the point estimates.

| Steps | Interaction predicted | Triangle observed | Combined predicted | Triangle observed |
|---:|---:|---:|---:|---:|
| 16 | 8.24 | 8.16 ± .53 | .38 | 1.14 ± .47 |
| 18 | 6.33 | 6.47 ± .43 | .64 | 1.76 ± .71 |
| 20 | 4.49 | 4.64 ± .32 | 1.26 | 2.72 ± .96 |
| 22 | 2.78 | 2.77 ± .22 | 2.37 | 4.11 ± 1.17 |
| 24 | 1.22 | .95 ± .20 | 4.08 | 5.99 ± 1.31 |
| 26 | −.16 | −.70 ± .24 | 6.49 | 8.49 ± 1.40 |
| 28 | −1.36 | −2.13 ± .30 | 9.67 | 11.74 ± 1.47 |
| 30 | −2.37 | −3.32 ± .34 | 13.65 | 15.88 ± 1.57 |
| 32 | −3.19 | −4.29 ± .38 | 18.45 | 21.07 ± 1.74 |

The combined saving was underestimated at every length on the triangle. At 32 the paired saving relative to the original 16-step trial was 11.83 ± 6.88 on the triangle and −1.83 ± 5.50 on the square. This possible length effect is uncertain. At 16, changing only the amplitude on the triangle saved 1.14 ± .47, from −23350.97 ± 6.49 to −23352.11 ± 6.15 (use the paired SE).

## The other interaction and the density law

The 4-to-8 **motion–amplitude** interaction is a separate quantity. The longer-flow proposal gave weight fractions of only .047 to .092 on these four arms. We rejected all four with no use in the density exponent. After inspecting that failed attempt, [two direct samples were registered](cell/short.md) in [ced1c5f](https://github.com/jjoshua2/open-problems/commit/ced1c5f5868997857f098cac065d29ffc808c470). The 42 result is an independent repeat. The 30 test probes a new triangular density.

Let $E_{ij}$ be the energy after i steps with spectral amplitude $j/8$. Motion and amplitude savings are $M=E_{44}-E_{84}$ and $A=E_{44}-E_{48}$. The interaction is $I=E_{84}+E_{48}-E_{44}-E_{88}$. Net saving is $M+A+I$.

| Triangle | M | A | Predicted I | Measured I | Net |
|---|---:|---:|---:|---:|---:|
| [42](cell/trishort42_results.json) | −5.26 ± .69 | −14.92 ± .87 | 22.136 | 22.140 ± .249 | 1.96 ± 1.30 |
| [30](cell/trishort30_results.json) | −10.72 ± 1.33 | −20.70 ± 1.45 | 34.668 | 35.671 ± .482 | 4.25 ± 2.30 |

Both passed the locked tolerance of 3 around $150(10/r_s)^{4/3}$. The discrepancy at 30 is about 2.1 estimated SE. A two-point exponent from the independent samples is $1.417\pm.052$ by first-order error propagation. A strictly constant exponent of 4/3 is still an approximation. The individual costs vary strongly with density and nearly cancel the coupling.

## Taking ideas back to the square

[Training scans](cell/scan.json) · [Joint fit](cell/joint.json) · [Held-out protocol](cell/cross.md) · [Commit b8aaf99](https://github.com/jjoshua2/open-problems/commit/b8aaf99f0f2a3005afccdc5abd2f8262ed5c9afc)

We used only the two 42 samples to train. The radial channels are the six Gaussian widths of the earlier model. At each width $a$ in .8, 1.3, 2 define

$$
M_{\ell i}=\sum_{j\ne i}e^{-z_{ij}/a^2}
\left[\sqrt{26\pi}(v_{ij,x}+i v_{ij,y})/a\right]^\ell,\qquad
D_{\ell a}=\sum_i \frac{4|M_{\ell i}|^2}{4+|M_{\ell i}|^2}.
$$

The full update adds orders 1, 2, 4 and 6 to the radial directions. For each geometry h, let $d_h$ be the exact derivative of the empirical energy and $B_h=K_h+.1\,\mathrm{diag}(K_h)$ the regularized kinetic metric. The joint model maximizes the smaller predicted saving across geometries. With a mixture fraction p on the triangle, write $d_p=p d_T+(1-p)d_S$ and similarly for B. Solve

$$
\min_{0\le p\le 1}\frac14d_p^TB_p^{-1}d_p,\qquad
\delta_*=-\tfrac12 B_p^{-1}d_p.
$$

For a fixed p this is the optimum of the weighted quadratic. At an interior minimum the envelope derivative equates the two predicted savings. At endpoints the limiting geometry supplies the smaller saving. [Implementation](cell_joint.py) checks this dual bound. Density changes multiply the update by $\sqrt{r_s/42}$.

The sign of the correction is unreliable in training. For old 16 the joint fit predicted 1.17 on the worse geometry and measured 1.52 on the triangle and 1.43 on the square in sample. Direct transfer of all 12 angular coefficients from triangle to square lost 8.87 ± 1.80. The spin extensions had noisy or failed contrasts and were left out of the registered comparison.

### Four reused square samples

Each sample was analyzed for earlier questions. The new fits exclude their energies and the [tests](cell/cross.md) were fixed before scoring. All entries below are at old 16. Positive means energy saved. The final column is a direct paired difference. Rows are not pooled.

| Sample | Triangle fit vs original | Joint vs original | Joint vs square fit |
|---|---:|---:|---:|
| [Balance 50](cell/balance_cross.json) | −5.79 ± 1.11 | .074 ± .308 | .003 ± .074 |
| [Fresh 50](cell/fresh_cross.json) | −7.70 ± 1.42 | −.778 ± .387 | .057 ± .111 |
| [Far 50](cell/far_cross.json) | −6.04 ± 1.17 | −.286 ± .459 | .074 ± .136 |
| [Dense 36](cell/dense_cross.json) | −9.61 ± 1.38 | .881 ± .616 | .214 ± .116 |

The joint full update beat the square-only fit in 4/4 point estimates as predicted, but beat the unchanged trial only 2/4 times. At 24 it beat the square-only fit only once. Removing all angular terms gave joint radial savings of .504, −.310, −.057 and .944 in the same row order. There is no clear improvement over the unmodified trial.

For the separate [square confirmation](cell/hold.md) we saw Balance before selecting the radial test and [froze](https://github.com/jjoshua2/open-problems/commit/13af593f41899835693a708aca153416d9ef0bc3) the update before sampling. The old 16 baseline failed the time-split gate with z=3.288 despite a .667 weight ESS fraction. The [primary comparison](cell/hold_results.json) stays rejected. No retries.

### Geometry-only chord control

For the square let $u_i=\sin^2(\pi x_i)$. The iso variant in [cell_bank.py](cell_bank.py) changes z in the outer radial correction only by

$$
\Delta z=\frac{26}{3\pi}\left[\sum_i u_i^2-\frac{\sqrt{3}}{2}\left(\sum_i u_i\right)^2\right].
$$

The first term cancels the square's fourth-order distortion. The second inserts the isotropic triangular one, since $b\sum_G(G\cdot x)^4=(\sqrt{3}/2)|x|^4$ for the triangular half-star. Keeping only the first term gives the flat control. At 24, iso saved −.007 ± .045, .014 ± .057, .085 ± .060 and .107 ± .079. That meets the 3/4 sign prediction, with weak evidence individually. Full quartic removal lost energy on all three 50 samples.

## A symmetry explanation for the transfer penalty

On the training samples at old 16, take the three fourth-order coefficients optimized on the triangle. Along this direction the predicted small-step saving is $s t-k t^2$. Moving to the square kept the [initial slope](cell/transfer.json) nearly unchanged (2.745 to 2.689) but increased the quadratic kinetic term k from 1.296 to 8.062. This is a feature-specific penalty. For the radial coefficients k changed little while the initial slope fell from 2.132 to .327.

If the initial slope transfers, the optimal multiplier scales inversely with k. [Rescaling by the ratio of the kinetic costs](cell_scale.py) at 42 reduced the fourth-order loss on reused square samples to roughly zero. The 16-step savings became .050 ± .156, −.123 ± .176, −.086 ± .174 and −.191 ± .200, in table order. Transferring equal kinetic norm via the square root of this ratio was less effective. These are retrospective tests.

**A uniform gas has an angular background on the torus.** For the single-bond function inside $M_{\ell i}$, integrate with respect to uniform area and multiply by 25 neighbors. Call the result $\mu_{\ell a}$. Under a symmetry rotation of order n, $\mu_{\ell a}=e^{2\pi i\ell/n}\mu_{\ell a}$. It must vanish unless n divides $\ell$. A fourth moment can therefore carry a coherent background on the square even when there is no electron ordering. The triangular cell forbids this term. For the sixth moment the roles reverse.

[Uniform quadrature](cell/uniform.json) on 64 and 128 points per axis agreed within $10^{-11}$. The square fourth moments at the three widths were −.1241, −.5512, −.7566. Triangular fourth moments vanished to floating-point precision. Triangular sixth moments were −.0138, −.0541 and −.0331. These are properties of the chosen coordinate features. A physical electron gas has exchange and Coulomb correlations in addition to this background.

We [registered](cell/center.md) a test after discovering the kinetic mismatch, [before calculating the centered results](https://github.com/jjoshua2/open-problems/commit/3dba803f1c026f3f635a3c1f9c5b86ffd8d1970f). Replace $M_{4i}$ by $M_{4i}-\mu_{4a}$ before squaring, keeping the transferred coefficients fixed. At square 42 this cut k from 8.062 to 1.983 at 16 and from 5.529 to 1.047 at 24. On the four reused square samples the centered version recovered 3.41 to 8.31 at 16 and 2.54 to 7.90 at 24 over the uncentered copy. Every one of those eight point estimates still lost to the unchanged model. See [Balance](cell/balance_center.json), [Fresh](cell/fresh_center.json), [Far](cell/far_center.json) and [Dense](cell/dense_center.json).

**Decision.** Keep the existing square baseline. Use the common energy law as a first estimate on both cells. For future angular features, account for symmetry-allowed offsets before training and test local slopes and kinetic costs separately. The next size with a common filled shell is a useful control for cell effects. A direct study of open-shell polarized 16 would also need a separately justified nodal prescription.

## Safeguards and replay

The three triangular draws use seeds 1790100 (42 long), 1790200 (42 short), 1790300 (30 short). The new square draw uses 1790400. Each uses 24 local chains alternating uniform and .14 compressed starts, spin swaps, 4800 warmup, stride 64 and 80 retained per chain. No refresh, restart or post hoc chain exclusion. Use the larger of blocked and delete-chain SE. Check movement, the shortest charge star, proposal energy, weight ESS fraction ≥.15, maximum chain mass ≤.25, rank and folded split R-hat ≤1.05 and start and time z ≤3. Check each arm and contrast. Pressure means the volume-adjusted log density change on eight backgrounds compressed down to .04. Admitted trials have negative pressure. These finite diagnostics cannot guarantee mixing. Weight ESS excludes autocorrelation.

[Independent checks](cell_check.py) compare the Numba sampler and differentiable wavefunction, rotation, periodic images, translation and fermionic signs, two Ewald widths, feature finite differences, and archive agreement. The new Cartesian calculation reproduced the earlier square 42 arm arrays to $1.24\times10^{-10}$ maximum absolute difference. [Inverse-map checks](cell/inverse.json) compare 24-step log amplitudes and Cartesian gradients in box units to forward evaluation on three points per geometry. The saved square 36 proposal uses the dense guide, while the square 42 proposal uses the transferred balance guide. A development check with the wrong guide at 36 failed and the guide selection was corrected before scoring.

Run **bash replay_cell.sh** from this directory in the [existing CPU environment](REFINE26.md) to check the checksum chain, arm comparisons, admission decisions, stored numerical checks and exponent. The fast replay uses saved arrays. **bash regenerate_cell.sh** in a disposable copy rebuilds estimators, training, independent checks and comparisons. Append **--sample** to repeat all four draws. Regeneration writes in place and needs space for temporary .cell banks. The ~1 GB response banks can be discarded after reproduction.

To evaluate the triangle at 42 from the frozen checkpoint, source env.sh, run bash compile.sh and use the following Python.

~~~python
from cell_state import build
psi = build(tri=True, r=42, m=24, key="fit")
# sign, logabs = psi(cartesian_positions_in_bohr)   # shape (batch, 52), up first
~~~

Use tri=False for the square. The independent coefficients in the return experiment are development trials. The baseline interface defaults to the two-anchor amplitude with no extra angular change.
