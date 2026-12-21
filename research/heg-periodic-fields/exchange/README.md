# A transferable three-electron amplitude and a matched crystal–fluid check

[Numerical summary](data/summary.json) · [Portable evaluator](patch.py) · [Parameters](portable.json) · [Analytic derivatives](dipole.h) · [Reproduction](replay.sh) · [Previous comparison](../lattice/README.md)

## What to run first

For the 114-electron square at $r_s=30$, use **softbare114_30**. Copy `patch.py` and `portable.json` together. The parent is the balanced, transferred Slater–Jastrow–backflow (SJB) state from [the earlier sweep](../stiffness/sweep.py). The additional parameters were learned on the target system. This is an internal research candidate requiring independent leaderboard evaluation.

```python
from patch import make_square
state = make_square("softbare114_30")
sign, logabs = state(x_bohr)    # (114, 2), spin-up first
```

For a different balanced backflow fluid try the following cheaper first step, evaluated on the original electron coordinates before any backflow. It works with one reference geometry per dimension, without energy or geometric data from the target.

```python
import numpy as np
from patch import frozen, log_patch
params = frozen(d, n, rs)
logabs = logabs_parent + log_patch(np, x_bohr.reshape(n, d)/rs, params)
```

Use `triangular=True` for a 60-degree triangular cell. The 2D examples have area $N\pi$ and the 3D cube volume $4\pi N/3$ in scaled coordinates. See the explicit cell-size checks. The function cannot represent arbitrary twists or cells by itself. It multiplies the parent by a positive scalar. Its sign, boundary phases and nodes are inherited from the parent. Tested using NumPy and native double precision. No JAX or QMBL verification is claimed.

## One field carries most of the benefit

Set $u_{ij}=(x_i-x_j)/3$ with periodic wrapping, using coordinates in units of $r_s$, $t=|u|^2$, and $w(t)=(1-t)_+^3$. Form

$$
h_{ij}=u_{ij}w(t_{ij})(t_{ij}-a),\qquad
F=\sum_i\left[\left|\sum_{j\ne i}h_{ij}\right|^2-\sum_{j\ne i}|h_{ij}|^2\right].
$$

Only triples with three different particle indices survive. The field has an exact gradient representation. With $s=(1-t)_+$, its pair potential is $\tfrac32[s^5/5-(1-a)s^4/4]$. Differentiate with respect to $x_i$ to recover $h_{ij}$. This connects the fit to the squared-gradient three-body family. Prior context includes [Kwon, Ceperley and Martin](https://doi.org/10.1103/PhysRevB.48.12037) and [Holzmann et al.](https://arxiv.org/abs/cond-mat/0304165). The focus here is the radial zero, the removal of redundant pair response, and transfer tests.

For the tested backflow fluids the compact empirical initialization is

$$
\boxed{a=2/(d+1),\qquad \lambda=r_s/(d+1).}
$$

These constants depend on the field normalization, including the cutoff 3. The coincidence with a cusp coefficient does not prove a cusp origin. The smooth term has zero slope at contact. Crystals and heavily dressed fluids show systematic departures.

Removing repeated labels is insufficient. Let $P$ be ten radial pair sums with kernels $w(t)(t-.42)^j$ and their products with the pair spin sign, $j=0,\ldots,4$. Project the residual force off this span,

$$
G_{ij}=K\left\langle\nabla F_i\cdot\nabla F_j\right\rangle,\quad K=\frac{5\,10^5}{Nr_s^2},
\qquad F_\perp=F-P^T(G_{PP}+.006\,\mathrm{diag}\,G_{PP})^{-1}G_{PF}.
$$

The log multiplier uses a centered argument $v=\lambda(F_\perp-\langle F_\perp\rangle)$. On 74/30, adding the raw field *raised* energy by 6.8 µHa/e in the paired screen. The geometric projection gave a 47.0 µHa/e saving. On 114/30 the same comparison is a cost of 5.7 versus a saving of 51.4. These are exploratory importance estimates. The linear system for the projection only needs coordinates.

For portability, [frozen.py](frozen.py) reuses the pair projection at TRI64/30 or BCC54-cell fluid/90, scales weights by $r_s/r_{s,0}$ and the offset by $Nr_s/(N_0r_{s,0})$. The gate is

$$
L(v)=s\left[\operatorname{asinh}(v/s)+z^3/6+7z^5/40\right],
\qquad z=\frac{v/s}{\sqrt{1+(v/s)^2}},\quad s=1.5N/N_0 .
$$

This smooths the tails while keeping the central response. The scale law is a design choice tested at finite sizes. Its thermodynamic accuracy is unknown. The separate 20-coefficient fit permits the full symmetric Gram matrix on four fields with weights $w,w(t-.42)$ and both spin-signed counterparts, plus ten pair sums. Off-diagonal Gram entries are stored once, in lower-triangle order. The initial 20-coefficient fit uses $s=1$ and drops the fifth power. The softened square variant multiplies all coefficients including the offset by 0.8 and uses the displayed fifth-order gate with $s=3$.

## Direct transfer without fitting at the target

Fresh Metropolis sampling, energies per electron in µHa. The comparison is to the specified SJB parent. The reference choices were developed with access to other exploratory data, so this is a transfer experiment and not a blind benchmark.

| System | Frozen gain | Corrected energy |
|---|---:|---:|
| TRI64/34 | 50.15 ± 3.02 | −28382.94 ± 1.40 |
| Square 74/30 | 43.08 ± 2.92 | −31855.09 ± 1.53 |
| Square 114/34 | 45.49 ± 2.52 | −28321.49 ± 1.46 |
| Cube 54/75 | 26.87 ± 1.00 | −10003.89 ± 0.54 |
| Cube 54/100 | 20.45 ± 0.81 | −7669.39 ± 0.53 |

The observed angular gains are not a license to add the same term again to a model containing a similar field. On the 74/30 star model the separately fitted correction saved 46.15 ± 2.87 and reached −31871.98 ± 2.23. Its parent already carries substantial three- and four-body terms. In the integrated estimator with old correction $U$ and new correction $V$, the added kinetic term is $K(2\nabla U\cdot\nabla V+|\nabla V|^2)$. [reconstruct.py](reconstruct.py) rebuilds the old gradient for all three affected archives. The initial cross-term-free screens were discarded.

## A quartic replaces the nonlinear shape search

For the local quadratic update, write the energy change as $2b^Tt+t^TGt$. On a genuine local energy bank, $b=\mathrm{Cov}(E_L,F)$. For the integrated banks include $K\langle\nabla U\cdot\nabla F\rangle$. This is a kinetic metric approximation to the energy curvature, not the exact Hessian.

Take $q=.42-a$ and $X(q)=(q^2,2q,1)^T$. After removing the ten radial coefficients by a Schur complement, the remaining quadratic cost has linear coefficient $B(q)=b_{\rm eff}^TX(q)$ and curvature $Q(q)=X(q)^TG_{\rm eff}X(q)$. Optimize the strength exactly in this surrogate by $\lambda_*=-B/Q$. The best shape maximizes $B^2/Q$. Away from $B=0$ it solves

$$
2B'(q)Q(q)-B(q)Q'(q)=0.
$$

The fifth powers cancel, leaving at most a quartic. [quartic.py](quartic.py) checks all real stationary points and the pure first field at infinity. Across [18 archives](data/quartic.json) the unpenalized quadratic score differs from an angular grid plus local search by under 0.014 µHa/e. The latter optimizes the unpenalized score of ridge-fitted weights. The quartic uses the regularized objective throughout. Accumulating the moments still costs work. Only the shape search is reduced to this small equation.

On 25 fluid archives from the bare square, twisted TRI64 and cubic SJB families, the median absolute deviation of the locally fitted strength divided by $r_s/(d+1)$ from unity was 4.63%, with maximum 14.41%. Replacing that fitted scalar by the rule while relaxing the pair terms changed the paired validation estimate by under 1 µHa/e in all 25. This set includes repeated densities, shared sources, and the discovery data. It excludes the dressed star series and crystals. Importance weights can be broad. Consult `response` in [the summary](data/summary.json) and the per-run `predict` files for ESS and individual effects.

The local metric cost of a fractional error $\epsilon$ in strength is just $\epsilon^2$ times the optimal scalar gain. This explains why a useful rule need not be exact. For fixed dimensionless wavefunction and field, $H=T/r_s^2+V/r_s$ implies an **affine** dependence of the metric step on density. In real transfers the probability measure changes as well. [affine.py](affine.py) separates the contributions on the second half of each bank.

| Parent | Kinetic part | Potential part | Net step | Rule |
|---|---:|---:|---:|---:|
| TRI64 fluid/30 | −4.21 | 14.04 | 9.83 ± 0.13 | 10 |
| Cube 54 fluid/90 | −9.02 | 33.01 | 23.99 ± 0.70 | 22.5 |
| Square star 74/30 | −5.13 | 13.90 | 8.78 ± 0.30 | 10 |
| TRI64 stripe/30 | −6.90 | 12.76 | 5.85 ± 0.19 | 10 |
| BCC54 crystal/90 | −3.20 | 12.23 | 9.02 ± 0.22 | 22.5 |

Crystal rows use the trial zero $a=2/3$ even in 3D and show the *fluid* strength for comparison. Re-estimate the crystal response. Simply halving the fluid rule gets the scale in some cases, but misses its density dependence.


## Square-cell candidates for independent testing

The unsoftened fit uses half the earlier chains to compute one linear update. The other half screens directions. A [separate scale screen](data/scaledipbare114_30.json) on the first fitted state suggested 0.8, 3, 2. The same settings were then used in the fresh 114 and 74 runs. All candidate energies below use the local kinetic energy on new chains. Reported errors are one statistical SE estimated from chain means, conditional on the chosen parameters. Runs of different lengths receive equal weight. The common parent uncertainty enters a pooled gain once.

| 114/30 run | Chains × saves | Burn, stride | Energy | Start split in SE | Time split in SE |
|---|---:|---:|---:|---:|---:|
| [First](data/softbare114_30.json) | 20 × 896 | 3000, 6 | −31866.55 ± 1.10 | +1.02 | −0.12 |
| [Repeat](data/repeat114.json) | 24 × 1024 | 3600, 6 | −31864.59 ± 0.81 | −2.93 | −0.57 |
| [Longer](data/long114.json) | 32 × 1280 | 5600, 7 | −31865.25 ± 0.67 | +0.24 | +2.11 |
| Equal-run mean | | | **−31865.46 ± 0.51** | −0.61 | +0.43 |

The 114/30 gain from its transferred SJB parent is **93.61 ± 1.89**. The mean difference of uniform and compressed starts is −0.62 ± 1.02, first half minus second half +0.46 ± 1.07 and direct minus Jackson–Feenberg kinetic energy +4.96 ± 4.28. The longer run has a +2.06 SE kinetic difference. Pooling cannot exclude common bias or erase a warning on a single run. The [PR 141](https://github.com/quantum-many-body-leaderboard/open-problems/pull/141) entrant estimate is −31826.58 ± 9.48. The apparent advantage is 38.88 ± 9.49 under independent error propagation across different evaluation protocols. It warrants a full independent test using the same verifier for both states.

At 74/30 the softened fit reached [−31884.72 ± 1.57](data/softbare74_30.json). This is 72.71 ± 2.94 below the parent but only 11.22 ± 8.74 below the [PR 95](https://github.com/quantum-many-body-leaderboard/open-problems/pull/95) entrant estimate. The kinetic differences for the two original fits and the softened fit at this size are +2.23, +2.03 and +2.06 SE. Treat that common direction seriously. [An alternative integration by parts](balance.py) applied only to the new smooth factor gives differences from direct evaluation of −0.31 ± 1.31 and +0.34 ± 1.26 for the two original 74 runs, +0.74 ± 1.18 and +0.29 ± 1.06 for original and softened 114 runs. This checks the added derivative terms and leaves parent bias possible. No leaderboard or PR changes were made.

### Computational cost

The extra pair sums, Gram products, gradients and trace take $O(N^2)$ for all electrons at fixed dimension, without enumerating triples. The determinant and backflow cost is separate. [increment.py](increment.py) is a smaller path for single-electron proposals with the **frozen rank-one** rule. Store $D_i=\sum_j h_{ij}$. If electron $i$ moves, put $e_j=h'_{ij}-h_{ij}$, $\delta D_i=\sum_j e_j$ and $\delta D_j=-e_j$ for $j\ne i$. Then

$$
\delta F=\sum_k(2D_k+\delta D_k)\cdot\delta D_k
-2\sum_{j\ne i}(h'_{ij}+h_{ij})\cdot e_j.
$$

Only the incident row is needed, with linear time and linear storage. Add the pair difference before taking the difference of the gated logs. For a local move an exact neighbor list covering the old and proposed locations could reduce work further. On 200 sequential proposals across five systems through 128 particles the largest difference against the full log ratio was $3.2\times10^{-14}$. This test checks algebra, with no speed claim about the full sampler.

## Which trial state wins under the same Hamiltonian?

The 2D competitors have the same 64-electron triangular supercell, spin balance, half twist along the first period and zero twist along the second. The 3D pair uses the same periodic 54-electron cubic cell. We corrected **both** competitors. The crystal is antisymmetric within spin, with periodized localized orbitals and a permutation-compatible correlation factor. The [translation estimator](../lattice/translate.py) restores total momentum through a signed ratio on pinned chains. The fluid uses direct sampling. Statistical errors omit finite-sample ratio bias, incomplete mixing, and variational and finite-size errors. The comparisons avoid matching a labeled displacement model to an antisymmetric fluid or comparing unrelated cells.

| Dimension | $r_s$ | Projected crystal | Fluid | Crystal minus fluid |
|---|---:|---:|---:|---:|
| 2 | 30 | −31880.32 | −31888.70 | **+8.38 ± 1.20** |
| 2 | 31 | −30930.57 | −30932.90 | +2.34 ± 1.19 |
| 2 | 32 | −30036.31 | −30032.87 | −3.44 ± 0.99 |
| 2 | 33 | −29195.09 | −29185.82 | −9.27 ± 0.83 |
| 2 | 34 | −28399.60 | −28385.69 | −13.91 ± 1.12 |
| 2 | 37 | −26256.22 | −26230.94 | −25.29 ± 2.63 |
| 3 | 60 | −12214.40 | −12267.01 | +52.61 ± 1.13 |
| 3 | 90 | −8460.18 | −8457.33 | −2.86 ± 0.88 |

At TRI64/30 [the earlier result](../lattice/README.md) was −23.06 ± 2.72. **Changing only the amplitudes reversed the ordering.** At 54/90 the earlier gap was −10.83 ± 0.61. The 2D crossing near 31–32 is specific to the chosen variational families and twist. Linear interpolation in $\sqrt{r_s}$ of the actual parameters at 30 and 37 produced the states at 31–34. The energy gap is smooth enough that midpoint forecasts from 30, 32 and 34 (+2.47 and −8.66) agree with the first measurements at 31 and 33 (+2.80 ± 1.28 and −8.51 ± 1.00). The fluids at 31 and 33 had been sampled when the forecasts were formed. Only the corresponding crystal results were new. See [the bracket test](bracket.py).

The table includes the fluid [audit runs](audit.py) at 31, 33 and 34. The first 31 run has a −2.11 SE start split and its repeat has a +2.55 SE kinetic difference. The first 33 run has a +2.94 SE kinetic difference. The initial 3D 60 fluid has a +2.01 SE start split, falling to +0.66 on the repeat. All runs are retained. The separate 34 structure replication below is kept out of this table to isolate the replication.

## Local spin geometry and a separate test for distant order

Use the [conditional free determinant](../lattice/texture.py) on the same positions, conditional on all exterior spins and the number $p$ of same-spin neighbors among the nearest six. Average over all 15 choices of positions for the minority pair using the squared determinants. Let $e_p$ be the observed probability for the minority pair to be opposite on the angular ring, minus this conditional reference. The local contrast is $e_4-e_2$ in percentage points. Neither the underlying geometries nor the twist are averaged over.

For $H_i=\tfrac16\sum_{j=1}^6\exp(6i\theta_{ij})$, [six.py](six.py) measures $\mathrm{Re}\langle H_i H_j^*\rangle-|\langle H_i\rangle|^2$ over pairs farther than $6.6r_s$ with disjoint neighborhood disks. Both averages use the same eligible pairs. Subtracting the mean distinguishes a preferred axis from connected fluctuations. The raw moment also matters for an explicitly pinned crystal. Jackknifing is by chain.

| $r_s$ | $e_2$ (pp) | $e_4$ (pp) | Contrast (pp) | Connected sixfold × $10^6$ |
|---|---:|---:|---:|---:|
| 30 | −1.340 | −1.016 | +0.325 ± 0.249 | 12 ± 75 |
| 31 | −1.018 | −0.558 | +0.460 ± 0.137 | 28 ± 55 |
| 32 | −0.925 | −0.242 | +0.683 ± 0.174 | 61 ± 62 |
| 33 | −0.740 | −0.119 | +0.621 ± 0.146 | 39 ± 55 |
| 34 | −0.287 | −0.210 | +0.076 ± 0.203 | 201 ± 73 |
| 37 | +0.359 | +0.811 | +0.453 ± 0.443 | −17 ± 175 |
| [34 replication](data/textureholdfluid64_34.json) | −0.352 | +0.002 | +0.354 ± 0.127 | 88 ± 53 |

**The positive contrast at 31–33 mostly reflects suppression of the straight minority pair for $p=2$.** Both categories can be below the free reference at the same time. The positive local contrast survives across a change of sign of the matched energy gap. It does not by itself select the lower-energy branch. In particular, the fluid providing these measurements is already higher in energy at 33 and 34.

After the first two interpolated 34 runs showed a positive distant sixfold correlation, a [separate fixed replication](hold34.py) used 48 chains, 4800 burn, 1536 saves, stride 7. Its energy is −28385.45 ± 0.50, with start and time splits +0.22 and −1.02 SE. Its kinetic difference is −12.14 ± 15.64, a noisy check. The sixfold sign repeated at 1.66 SE. The first two runs and replication are reported separately because this density was selected after screening. The 32 runs also varied substantially, with individual connected estimates −86 ± 124, +279 ± 82 and −10 ± 112 in the same units. The [frozen 34 model](data/texturefrozenbf64_34.json) gives a larger local contrast +1.144 ± 0.453 pp, another reason to compare different states at fixed size.

On the same [34 replication](data/axisholdfluid64_34.json) the distant spin-axis product is +0.001583 ± 0.000195. Its marginal product is larger, +0.002416. Subtraction leaves **−0.000833 ± 0.000181**, falling to −0.000263 ± 0.000112 after accounting for conditional free exchange on one side. This signed twofold measurement concerns the minority spin axis. It is distinct from charge sixfold order. Finite cell constraints, the selected last occupied orbital and the half twist may all matter. Establishing a phase would require more sizes, occupations and twists, both translational and orientational correlations over a distance range, and competitive energies on the same Hamiltonian.

## Which spin configurations can mix?

For two real, normalized, pinned crystal states $A,B$, [bridge.py](bridge.py) estimates the relative normalization by equating the two logistic overlap averages on their own chains. On the equal mixture of the two squared wavefunctions use the bounded weight $W=2AB/(A^2+B^2)$. Its mean is the signed overlap. The residual coupling is the mean of $W(E_L^A+E_L^B-E_A-E_B)/2$. The energy factor is unbounded. Small overlap can defeat the estimator even when every weight is bounded. The two-state generalized eigenproblem uses these matrix elements. Phases of individual determinants affect signs, and the energy splitting is invariant under a global sign change.

At [TRI64/30](data/crystal64_30_pair.json) one adjacent opposite-spin pair exchange gives 78 samples within one natural log unit of equal normalized amplitude. The mean absolute weight is 0.02406 ± 0.00101, the signed overlap 0.01592 ± 0.00091, and the residual coupling +0.147 ± 0.147 µHa/e. The other bond direction gave 58 near-equality samples. At 25 and 37 the first bond gave +0.559 ± 0.158 and +0.090 ± 0.039 µHa/e with 191 and 53 such samples. The 25 run had a +2.38 SE kinetic imbalance. A single pinned defect is not a bulk exchange constant. Multiplying by the number of bonds ignores interference and nonorthogonality.

The four-site change and row change both gave **zero** near-equality samples at 30. So did all six pairs among stripe, zigzag, half and block patterns at both 30 and 37. The simple image-summed Gaussian determinant proxy at 30 drops from 0.0422 for one bond to 0.00265 for four sites, $1.05\times10^{-5}$ for a row and $9.58\times10^{-11}$ for stripe against half. The latter proxies are only indicators of the overlap problem. Discard quantitative inferences from the corresponding tiny measured gains. The 3D exchange data are also sparse. In particular [54/140](data/pair54_140.json) fails badly with energy R-hat about 2.30. Start or time warnings also affect the row at 30, pairs at 20, 34, 40 in 2D and 100 in 3D. These exchange experiments used the earlier pinned states, separately from the corrected fluid/crystal comparison.

## What is likely to last

1. Project redundant pair response out of a proposed new angular field. On a dressed parent include the old amplitude gradient. The same projection can serve as a control when comparing nodal proposals. A change to the positive amplitude cannot repair nodes.
2. Start a larger fluid with the frozen correction. For a nodal comparison re-solve the small amplitude system on each candidate before scoring it on independent chains. Use the pair-projected shape as an initialization and allow a separate response in a crystal. Stress-test the global gate as size increases. It couples distant regions and is not exactly additive on independent subsystems.
3. Test TRI64/31–34 with the reflected frontier occupation, additional twists and a larger commensurate triangular cell. Keep the 34 distant signal as a separate hypothesis from the 31–33 local contrast. Test short spin exchanges with explicit intermediate distributions before spending compute on global pattern superpositions. In 3D, the close competition at 54/90 is a good place to compare one nodal change after amplitude reoptimization.

## Checks and reproduction

Run `python exchange/check.py` from the research root with NumPy for the archived and portable checks. [Parity tests](data/parity.json) compare seven square states to native evaluations on 80–168 saved configurations each. Signs agree, maximum log error is below $5\times10^{-12}$, and same-spin exchanges and periodicity were checked. Compressions by 0.45, 0.60, 0.75, 0.85 all lowered the sampled logs. The least negative change for the softened 114/30 at 0.85 was −358.35. This is a limited stress test. [Explicit triples](data/verify.json) agree within $6\times10^{-13}$. For the directly checked native states the Richardson finite-difference trace discrepancy contributes less than 0.00014 µHa/e on the test configurations. The star path instead checks its integrated estimator separately.

Use `bash exchange/replay.sh` in a disposable checkout with NumPy, SciPy, a C++17 compiler and OpenMP to rebuild the research stages and earlier banks. The scripts were run in stages with existing parent banks, not as one cold replay. Large walker arrays and compiled binaries are regenerated locally. The native routines are for the tested shapes only, with at most 128 electrons in the new field routines. The generator also depends on earlier native sources created by the parent scripts. Early exploratory outputs using a capped edge list on dense starts were invalidated. The edge storage now admits all pairs. The 3D kinetic diagnostic uses the log Laplacian and gradient square together. The included runs use the corrected versions. Raw statistics and seeds are under [data](data/).

