# Periodic electron crystals against backflow fluids in the same cell

This study asks how close the two trial families come under the same finite Hamiltonian. The most important correction was restoring total momentum in the crystal. At 54 electrons and $r_s=84$ it changes which trial state wins. A separate spin test on the triangular lattice finds four nearly degenerate trial energies with very different local spin patterns.

[Matched energies](data/summary.json) · [NumPy evaluator](state.py) · [Native model](fermion.cpp) · [Translation integral](translate.py) · [Spin controls](texture.py) · [Run sequence](replay.sh)

## Matched comparisons

All energies below are in microhartree per electron. $\Delta=E_{\rm projected\ crystal}-E_{\rm backflow\ fluid}$. Positive favors the fluid. These are fixed families at one size per dimension. Errors describe Monte Carlo sampling only. No finite-size extrapolation, twist average or phase boundary is inferred.

| Cell | $r_s$ | Fluid | Projected crystal | $\Delta$ |
|---|---:|---:|---:|---:|
| BCC54 | 60 | −12236.86 | −12185.05 | +51.81 ± 1.32 |
| | 75 | −9977.02 | −9968.07 | +8.95 ± 1.01 |
| | 81 | −9297.31 | −9295.61 | +1.70 ± 0.56 |
| | 82.5 | −9141.17 | −9142.39 | −1.22 ± 0.77 |
| | 84 | −8990.13 | −8993.08 | −2.95 ± 0.55 |
| | 90 | −8433.96 | −8444.79 | −10.83 ± 0.61 |
| | 100 | −7648.94 | −7668.21 | −19.27 ± 0.70 |
| | 120 | −6452.88 | −6480.07 | −27.19 ± 0.72 |
| | 140 | −5585.16 | −5615.58 | −30.42 ± 0.37 |
| TRI64 | 20 | −46187.53 | −46062.30 | +125.23 ± 4.67 |
| | 25 | −37661.81 | −37643.26 | +18.55 ± 3.58 |
| | 27 | −35092.26 | −35089.25 | +3.01 ± 1.97 |
| | 30 | −31832.70 | −31855.76 | −23.06 ± 2.72 |
| | 34 | −28333.55 | −28380.35 | −46.81 ± 2.04 |
| | 37 | −26182.00 | −26237.72 | −55.72 ± 1.86 |
| | 40 | −24334.42 | −24401.09 | −66.67 ± 1.83 |

The 3D cube contains $3^3$ BCC unit cells, 27 electrons of each spin, periodic boundaries and opposite spins on the two sublattices. The 2D cell contains $8^2$ triangular primitive cells, 32 electrons of each spin and area $64\pi$ in scaled coordinates. Both 2D states have the same antiperiodic first period and periodic second period. A half twist permits a real basis with 16 sine/cosine pairs per spin. There is a tie at the last pair. A stable sort selects one occupation. Its reflection is tested separately.

At 81, 82.5 and 84, [window.py](window.py) interpolates dimensionless fluid coefficients and actual crystal parameters linearly in $\sqrt{r_s}$ between 75 and 90 without fitting to the interior energies. Runs at 81 and 84 were repeated. At 20, 25 and 27 in 2D both sides start from 30 with smooth amplitudes and crystal precision scaled by $\sqrt{r_s/30}$, the cusp reset analytically, and two optimization steps. These comparisons could move with better nodes on either side. Comparing the 64-site triangular crystal directly with the 74-electron square fluid, or the 54-electron crystal with a corrected bulk fit, would introduce different finite-size errors.

## Deriving the center-of-mass correction

Let $x$ be Cartesian coordinates in units of $r_s$ and $a$ the precision in $\exp(-a|x-R|^2/2)$. For a single unwrapped image, every permutation in a determinant expansion obeys

$$
\sum_i |x_i-R_{\pi(i)}|^2 =
N|\bar x-\bar R|^2 + \sum_i|(x_i-\bar x)-(R_{\pi(i)}-\bar R)|^2 .
$$

The same center-of-mass Gaussian factors out of the whole signed sum, even with translation-invariant pair and many-body factors. Its mass is $N$ and its probability variance is $1/(2Na)$ per component. Integrating over all common translations removes this factor. The resulting kinetic saving per electron is

$$
\boxed{\frac{E_{\rm pin}-E_{P=0}}{N}=\frac{d a}{4 N r_s^2}}\quad\text{(Hartree, unwrapped Gaussians).}
$$

For $a\propto\sqrt{r_s}$ this scales as $1/(Nr_s^{3/2})$. Tapering and different winding sectors spoil exact factorization. The formula is a useful prediction. The table above uses the full signed integral, with no analytic subtraction applied to the data.

| Test | Predicted saving | Measured |
|---|---:|---:|
| 54/90, longer repeat | 6.012 | 6.047 ± 0.054 |
| 54/120 | 3.934 | 3.948 ± 0.047 |
| 64/30 | 13.462 | 13.296 ± 0.222 |
| 64/37 | 9.350 | 9.314 ± 0.203 |

At 84 the pinned average is −8986.34, or 3.79 above the fluid. The projection saves **6.74 ± 0.06** and puts the crystal 2.95 ± 0.55 below it. See the [first calculation](data/window84.json) and [repeat](data/rerun84.json). The sampling errors for the saving use paired estimates.

For the actual projection write $\psi_\pm=\psi(X\pm\delta/2)$, $P\psi=\int T_\delta\psi\,d\delta$. Translation symmetry gives $P^2\propto P$ and $[P,H]=0$. Therefore

$$
E_P=\frac{\int dX\,d\delta\,\psi_-\psi_+(E_L^-+E_L^+)/2}
{\int dX\,d\delta\,\psi_-\psi_+}.
$$

[translate.py](translate.py) draws common shifts from a wrapped Gaussian of width $\sqrt{2/(Na)}$ mixed with 3% uniform shifts over a spin-preserving translation cell. A random shift of the pinned-chain draw generates the bridge density $0.92\psi_0^2+0.04\psi_-^2+0.04\psi_+^2$. Divide the signed product by this density and the shift proposal. This retains support near midpoint nodes. The weight ESS fractions are about 0.95–0.97 for the primary translation runs and exclude chain autocorrelation. This is a ratio estimate on direct pinned-chain samples. Finite-sample bias and imperfect mixing remain possible.

## Periodicity, antisymmetry and the cusp

Multiplying a fixed-label harmonic displacement wavefunction by a determinant would leave a label-dependent multiplier under electron exchange. Instead the harmonic calculation supplies a target for an initial projection onto permutation-compatible functions. Production states have one Slater determinant per spin and a symmetric positive correlation factor. Each localized orbital sums images with the required twist sign. With $L$ the shortest cell period and $t=\mathrm{clip}[(1-4|x-R|^2/L^2)/0.36,0,1]$, a single image contributes

$$
e^{-a|x-R|^2/2}t^3(10-15t+6t^2).
$$

At most one image per site is inside support. Its first two derivatives vanish at the boundary. For pair distance $x$, spin product $s=+1$ for equal spins and $-1$ otherwise, and $y_k=x/R_k$, the log correlation per pair is

$$
u_s(x)=-\frac{1.3r_s}{6(d+s)}(1-x/1.3)_+^6
+\sum_k(q_k+s p_k)(1+4y_k)(1-y_k)_+^4 .
$$

Thus $u_s'(0)=r_s/(d+s)$ and the smooth basis cannot change the slope. There are six charge and six spin coefficients in 3D, nine of each in 2D, plus one crystal precision.

[solve.py](solve.py) uses 1,536 Gaussian configurations with translations removed. With $H$ the scaled lattice Hessian and $u$ the displacement, the target log gradient is

$$
-\sqrt{r_s}H^{1/2}u+\nabla_u\left[-\tfrac43\sqrt{r_s} V_3(e^{-0.47H^{1/2}}u)\right].
$$

Subtract the known cusp gradient and project onto $-u$ and the pair gradients with a standardized ridge of 0.002. The cubic and bare targets differ, so their projection errors alone cannot establish an energy gain. Direct sampling then optimizes the actual Slater state using energy covariance and a regularized gradient metric. Coordinate gradients and Laplacians are analytic, with a centered difference for the precision parameter derivative. The usual crystal fit has six updates on 12 chains with 240 saves each, then 20 fresh chains with 768 saves each. Starts alternate between harmonic draws and tight site noise. The 2D fluid also uses uniform starts. Metropolis-adjusted Langevin steps are mixed with single-electron proposals.

[continue54.py](continue54.py) continues the previous 3D fluid in dimensionless coordinates with four amplitude steps and one backflow step. In 2D [bf2.py](bf2.py) takes the backflow from the square 74/20 state, keeps its dimensionless shape, and updates the pair amplitudes five times. At 30 this lowers the TRI64 energy by **81.74 ± 3.00** versus the separately fitted plain Slater–Jastrow fluid. [hop.py](hop.py) screened opposite-sublattice hopping in the crystal on held-out chains. None of the four proposed directions cleared two standard errors. No hopping is included in the table.

## A spin degeneracy with a testable interpolation

Let $i,j$ index triangular sites and choose any periodic signs $\tau_j$. Define

$$
\sigma_{ij}=(-1)^i\tau_j,\qquad
C=\frac1{L_y}\sum_j\tau_j\tau_{j+2}.
$$

Each horizontal neighbor is opposite. Of each pair in the rows above and below exactly one has the same spin. Those two same-spin bonds lie on a straight line precisely when $\tau_{j-1}=\tau_{j+1}$. The fraction of straight pairs is $(1+C)/2$. Assign a spin energy $J_b\sigma_i\sigma_j$ to each unordered bond in shell $b$. Summing the three positive bond directions at distances $1,\sqrt3,2$ gives $-1,-C,1+2C$ per site. Thus

$$
\boxed{e=e_0-J_1+J_3+(2J_3-J_2)C}.
$$

[check.py](check.py) verifies the identity for all 256 row strings of period dividing eight. In particular, an alternating-column stripe has $C=1$, a repeating ++−− zigzag has $C=-1$, and +++− has $C=0$. The third energy was predicted to be the midpoint before running that pattern. [zigzag.py](zigzag.py) refits width and amplitudes and projects each choice with its own translation period.

| $r_s$ | Zigzag minus stripe | Predicted midpoint | Measured +++− | Difference |
|---|---:|---:|---:|---:|
| 30 | +0.37 ± 2.14 | −31855.57 | −31854.02 | +1.56 ± 2.14 |
| 37 | −0.53 ± 1.83 | −26237.98 | −26236.58 | +1.40 ± 1.58 |

**The midpoint survives every radial pair range.** For displacement $(a,b)$, the site average is $(-1)^a C_b$ with $C_b=\langle\tau_j\tau_{j+b}\rangle$. Reflection $a\mapsto-a-b$ preserves $a^2+ab+b^2$ and reverses the sign for every odd $b$. Thus odd row separations cancel separately within every radial shell. More generally, any translation-invariant bilinear interaction with that reflection symmetry reduces to a sum over even row correlations, at any even period. On the eight-row torus $C_6=C_2$, leaving just

$
e=A+B C_2+D C_4 .
$

The exhaustive test checks each minimum-image shell separately for all 256 strings. Stripe, zigzag and +++− all have $C_4=1$. Their midpoint relation can be violated by anisotropy (including boundary effects), multispin interactions, or pattern-dependent relaxation. Adding longer-range isotropic pair exchange alone cannot violate it. This is an identity for lattice spins, with no assumption that the full continuum problem has already reduced to this model.

A fourth pattern ++++−−−− keeps $C_2=0$ and reverses $C_4$ to −1. It costs zero relative to +++− in the three-shell model, and $-2D$ in the general radial pair model. The [30 calculation](data/block64_30.json) gives **−2.49 ± 2.35** and the [37 calculation](data/block64_37.json) gives **−0.12 ± 1.61**. The fourth-row coupling is unresolved. At both densities the data also permit all four energies to be equal. Only the combination $J_2-2J_3$ would be accessible from the original endpoint splitting under the three-shell assumption.

## Implications for an intermediate phase

[texture.py](texture.py) uses every third saved parent configuration. For a center with $p=2$ or 4 same-spin neighbors among its nearest six, the minority pair is straight when its indices differ by three in circular order. Its conditional baseline is the free determinant with the same twist and exterior labels, summing all 15 possible minority pairs via minors. Selected cases are verified by direct determinant evaluation. This baseline controls free exchange at fixed geometry. It does not model the interacting conditional distribution. Define the local contrast as the excess straight probability in $p=4$ minus that in $p=2$.

At 30 the stripe and zigzag parents both give $p=2$ about 74.8% of the time. Yet the conditional excess within $p=2$ is **+51.05 versus −4.88 percentage points** and the local contrast switches from −11.65 to +8.74 points. The $p=4$ class is rare in both (about 0.5%). A local sign reversal can accompany almost indistinguishable energies.

For distant correlations require separation above $6.6r_s$ and above the sum of both six-neighbor radii. The real part of the product of complex sixfold bond averages, with the second conjugated, is $0.01659\pm0.00031$ for stripes, $0.01405\pm0.00039$ for zigzags and $-0.000162\pm0.000156$ for the 30 backflow fluid. These are parent diagnostics. Projected energies and parent observables have different sampling measures.

[stability.py](stability.py) freezes the 37 fluid shape, scales only the smooth amplitudes by $\sqrt{r_s/37}$ and resets the cusp. At 40 the initial and fresh runs give −24339.48 ± 0.98 and −24339.59 ± 0.98, respectively. The fresh run beats the primary independently fitted 40 fluid by **5.17 ± 1.83**. Using it would reduce the crystal lead from 66.67 to 61.50. The main table keeps the original protocol for all densities. At 30 the frozen shape instead costs 3.78 ± 2.56. The transfer is a useful competing initialization.

| Liquid | Local contrast (percentage points) | Distant sixfold |
|---|---:|---:|
| Frozen 30 | +0.012 ± 0.288 | −0.000128 ± 0.000095 |
| Frozen 34 | +0.729 ± 0.326 | +0.000116 ± 0.000101 |
| Reference 37 | +0.035 ± 0.271 | +0.000187 ± 0.000129 |
| Frozen 40 | +1.026 ± 0.209 | +0.000159 ± 0.000120 |
| Frozen 40, fresh seed | +0.750 ± 0.240 | −0.000012 ± 0.000069 |

The separately optimized 34 runs give +0.909 ± 0.323 and +0.724 ± 0.353 points. The first had a start-group warning. The 37 result breaks any simple monotone onset story.

**A false positive for long-range correlations.** Form $A$ from the mean of $e^{2i\theta}$ over the two minority bonds with a minus sign for $p=4$. Set $R=A-E_{\rm free}(A\mid\text{geometry, exterior},p)$. In the fresh 40 sample, the raw distant $\mathrm{Re}\langle A_i A_j^*\rangle$ is $0.002251\pm0.000301$. Even after free exchange subtraction on the first end, $\mathrm{Re}\langle R_i A_j^*\rangle=0.000663\pm0.000195$. The half twist and selected occupation can favor an axis. [connected.py](connected.py) subtracts the product of means under the same pair selection, recomputing the full expression for each omitted chain.

$$
C_{RA}^{\rm conn}=\mathrm{Re}\left(\langle R_i A_j^*\rangle-
\langle R_i\rangle\langle A_j^*\rangle\right).
$$

The resulting [connected correlations](data/connected.json) are $-0.000100\pm0.000276$ for $AA$ and $+0.000191\pm0.000177$ for $RA$. A preferred mean axis can account for much of the apparent alignment. This test alone cannot distinguish explicit pinning from spontaneous order already selected by a field. The earlier 40 sample gives a negative connected estimate. The data do not establish long-distance spin or hexatic order.

[mirror.py](mirror.py) tests a second fluid node choice by reflecting the last pair $(1.5,-2)\to(3.5,2)$ in reciprocal coordinates for both spins. The reflection preserves the twist and maps the remaining occupied space onto itself. For $B$ the reflection of $A$, $c=2AB/(A^2+B^2)$ is bounded. Since $c$ and $c(E_A+E_B)$ are reflection invariant, their expectations under $A^2$ equal those under the equal mixture. The even/odd energy equals $(\langle E_A\rangle\pm\langle c(E_A+E_B)/2\rangle)/(1\pm\langle c\rangle)$. [None of the twelve runs](data/mirror.json) resolves a gain above two standard errors. A single paired reflection covers only two of the possible open-shell determinants.

The next phase test should include multiple twists and increasing matched cells, with energy competition, orientation relative to the twist, connected correlations versus distance, and charge and spin structure factors on the same samples. A broken-symmetry crystal trial is a useful positive control. Its built-in axis cannot by itself show that the unconstrained fluid selects that order.

## When a more accurate cubic filter costs energy

For a conserving three-phonon triad let $\Omega=\omega_a+\omega_b+\omega_c$ and $T$ be the cubic vertex contracted with the polarizations. For $f(\Omega)=\sum_m w_m e^{-s_m\Omega}$, completing the square in the leading cubic energy gives the fractional loss

$$
\mathcal L=\frac{\sum W[1-\Omega f(\Omega)]^2}{\sum W},
\qquad W=\frac{|T|^2}{\omega_a\omega_b\omega_c\Omega}.
$$

[filters.py](filters.py) sums all conserving nonzero triads and polarizations, using weighted mean frequencies within bins of width $10^{-5}$. For fixed times, $X_m=\Omega e^{-s_m\Omega}$ gives the normal equations $\langle XX^T\rangle_W w=\langle X\rangle_W$. These coefficients depend on lattice dynamics alone. [Eight cell calculations](data/filters.json) reach 1,024 electrons in each dimension. The suggested dimensionless times $(0.405,2.88)/\omega_{\max}$ work well, with weights from the normal equations.

| Cell | Single filter loss, ppm | Supplied two-filter loss, ppm | Scaled times, solved weights, ppm | Optimized two-filter loss, ppm |
|---|---:|---:|---:|---:|
| BCC54 | 4722 | 74.4 | 47.5 | 19.2 |
| TRI64 | 2189 | 55.7 | 52.2 | 5.9 |
| BCC1024 | 3696 | 92.5 | 66.8 | 30.3 |
| TRI1024 | 2487 | 59.1 | 55.7 | 17.8 |

At finite density the asinh gate changes the optimization criterion. [matched.py](matched.py) compares both filters on 16,384 shared independent harmonic draws with antithetic signs, full Ewald potential, integration by parts, and 64-block jackknife. In 2D the unmodified $1/x$ has a divergent second moment for a smooth nonzero contact density. Subtract the zero-mean divergence $\Delta\phi+2\nabla\log|\psi|\cdot\nabla\phi$ from the scaled potential, summing $\phi'(x)=(1-x/0.53)_+^4/2$ over pairs. The leading singularity cancels without changing the mean. A Gaussian density is used for importance sampling, with the gated density in the divergence identity.

| Labeled harmonic chart | $E_{\rm supplied\ two}-E_{\rm single}$ |
|---|---:|
| [54/90](data/matched54.json) | +0.400 ± 0.093 |
| 54/120 | +0.215 ± 0.053 |
| [64/30](data/matched64.json) | +0.380 ± 0.189 |
| 64/37 | +0.225 ± 0.122 |

The single filter uses $(s,w)=(0.47,4/3)$. The supplied 3D times and weights are (0.2506, 1.7965) and (0.6811, 2.9467). The 2D values are (0.311, 2.182) and (0.842, 3.504). These are paired, reweighted, fixed-label tests with shared noise across densities. They favor keeping the cheaper single filter for initialization. They exclude neither a different optimal gate nor a gain after a fermionic refit.

## Reproduction and limits

From the research directory run `python lattice/check.py` for fast NumPy-only archive checks and `python lattice/summary.py` for the energy table. [state.py](state.py) reads relative to its own path. For example, `make(3,90)(x)` returns the sign and log absolute value of the pinned state for spin-blocked Cartesian coordinates in units of $r_s$. `make(2,30,'zigzag',grid=4)` uses a finite signed translation quadrature for cross-checks. Production uses the continuous stochastic integral instead.

`bash lattice/replay.sh` lists the native builds and all stages in dependency order. It requires the parent research tree, Python with NumPy and SciPy, C++17 and OpenMP, and the dependencies of the earlier replay if starting cold. Keep the working directory at `research/heg-periodic-fields`. Native builds are specialized to the current machine and sizes. Local chain banks go to `../banks`. The archive includes seeds, parameters and diagnostic summaries. Stages were run in batches. The full cold replay starting with the older studies has not been rerun end to end. Random streams, eigenspace choices and floating point can differ across builds.

* [Independent log, sign, twist and finite-difference checks](data/verify.json) cover the two crystals and the 2D plane waves. Kinetic discrepancies were below 0.001 microhartree per electron on the tested configurations, including separate backflow finite differences. [Portable tests](data/portable.json) compare the NumPy and native pinned models, same-spin exchange and translation periods.
* Standard errors use independent chain means or delete-one-chain ratios. [summary.py](summary.py) averages repeated runs equally, propagating errors in quadrature. It retains both runs at 81, 84 and 27, the repeated 60 and 140 fluids, 90 crystal and 34 fluid. No uncertainty for trial-family bias is included.
* Starting-group or time contrasts above two standard errors occur in the first 60 and 140 fluids, 90 crystal, both first 81 runs, first 34 backflow fluid and the repeated 27 crystal. The last has time contrast 2.60 and kinetic balance −2.72. Kinetic balance also exceeds two standard errors in the 30 four-row block, 37 stripe, 40 plain Slater fluid, frozen 30 and repeated 34 backflow fluid. Treat the near ties as unresolved. An early low-acceptance 3D pilot and an incorrect plane-wave initialization were replaced before these production runs.
* `repfixed64_40` reused the primary seed with different chain lengths. It is excluded from independent evidence. `freshfixed64_40` uses 66040000 versus 64040000 for the primary frozen run. Multiple exploratory contrasts share configurations. Nominal errors are descriptive and are not adjusted for selection.

