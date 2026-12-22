# Does the low-wavevector spin response peak at 30–33?

The 128-electron trial shows a smooth redistribution of spin weight from $2 \le q r_s < 3$ into lower modes. The largest individual candidate peak failed an independent test. We see exchange anisotropy amplified by interactions, with no reproducible extra peak in this family. The experiment uses fluid trial functions and equal-time correlations. It does not determine a thermodynamic phase boundary.

## A new cell and a prediction made before sampling

[The frozen calculation](https://github.com/jjoshua2/open-problems/commit/cb1960671f80e348151cac190a83255d2e20d8b5) used the first 120-electron stream to predict the two components below. In the triangular basis the new cell has rows $(12,-8),(-2,12)$ with determinant 128. Balanced 64+64 Fermi seas at half twists 10 and 11 have closed shells. The trial uses the 64/32 fluid parameters with the specified extensive offsets scaled by size. The density sweep changes selected amplitude coefficients by $\sqrt{r_s/32}$ at fixed scaled nodes. See [sampler](prospect.py) and [transport](dens128.py).

For one of each $\pm q$ pair write $S_s(q)=|\sum_j\sigma_j e^{iqx_j}|^2/N$. Form the complex quadrupole $Q=\sum_q v_q(S_s(q)-1)$ with $v_q=-2W(q)\exp(2i(\phi_q+\pi/6))/N$ and the same [radial weighting](../spectra/spin.py). In each low band use the 120-cell interacting to free ratio of summed structure factors, cubed, times the new free twist contrast. Map the five low angular components into three high ones with the 120-cell within-twist covariance regression. This is a transport hypothesis for a change of determinant. The covariance identity is exact for infinitesimal log-amplitude tilts.

| Imaginary 11 minus 10 at 32 | $q r_s<3$ | $3\le q r_s<9$ |
|---|---:|---:|
| [Forecast](data/forecast128.json) | +.066788 | +.000783 |
| [First 16 × 608 per twist](data/observed128.json) | +.06763 ± .00515 | +.001051 ± .000113 |
| [Longer warmup 16 × 640](data/window128.json) | +.06674 ± .00413 | +.000830 ± .00014 |
| [Spin exchanges 16 × 1152](swaps.py) | +.06504 ± .00356 | +.00085 ± .00014 |

Errors here exclude forecast uncertainty. The first high component missed by 2.4 sampling errors and had a start warning. The second run increased burn-in from 3,400 to 5,500. The third used 6,000 burn-in and a 20% mixture of uniformly drawn up/down coordinate exchanges with the original transition. This symmetric proposal preserves the target with the usual squared-amplitude Metropolis ratio. The last two tests resolved the discrepancy in the primary components. Other diagnostics remain imperfect. For example the 32 repeat has a first-mode start split of 3.57 and a 2–3 band time split of −4.05 in individual twists. The swap run still has a 3.44 start split in that band. All split scores are included in [window128](data/window128.json), where 0 denotes the initial 32 sample and −1 the swap run. Samples were started from alternating uniform and perturbed lattice configurations. The reported chain errors cannot exclude systematic trapping.

## Look for a peak in the modes themselves

We searched the direct, independently generated density runs for an excess at 31–32 relative to the endpoints. Use the contrast $(S_{31}+S_{32}-S_{30}-S_{33})/2$. The [scan](search.py) controls the maximum absolute studentized statistic across **all** distinct half-space spin modes below 3 within each cell. It enumerates the $2^{15}$ sign patterns up to overall sign on 16 chain contrasts, preserving the correlations between modes. These are approximate null probabilities under independent, sign-symmetric blocks. The test is exploratory and the probabilities do not adjust for the other contrasts or cells.

| Cell | Number of modes | Largest mode | $q r_s$ | Signed statistic | Maximum-test probability |
|---|---:|---|---:|---:|---:|
| 64 | 75 | (5,4) | 2.182 | −3.63 | .159 |
| 128 | 146 | (0,3) | .945 | +3.65 | .275 |

The [31-only and 32-only tests](data/scan.json) also give probabilities above .56. The strongest 128 feature initially had $S_s=.563,.652,.623,.590$. On independent 32 swap chains, reweighting the same coordinates to each density gives [.5961, .6014, .6066, .6116](data/confirm.json), with effective weight fractions at least .917. The candidate middle excess fell from .0607 to **.00019 ± .00010**. The selected mode passes both start and time splits within 1.5 errors on the swap chains. This is a correlated comparison within one analytic family. Only 32 was directly sampled in the swap test.

The mean $S_s$ below 1 shows a middle excess of +.02455 ± .01093 at 64 and −.00025 ± .00597 at 128. In the 2–3 band these are −.01287 ± .00399 and −.00124 ± .00267. The difference between sizes is also affected by cell geometry, twists and the transferred trial.

## Measure smooth changes more precisely

Within each of the two 128 twists, [evaluate](bridge.py) all four amplitudes on all four independent banks. With $u_i=|\psi_i|^2$ and equal sample counts solve $Z_i\propto\sum_x u_i(x)/\sum_j[u_j(x)/Z_j]$ by iteration. Use the corresponding normalized weights, refitting all normalizations in each chain jackknife. This cancels much of the noise when comparing nearby densities. [Weight ESS](data/pool128.json) is 95.6% or better. That measures overlap and does not count independent Markov samples.

| 128, within-twist estimates averaged | 30 | 31 | 32 | 33 | 33 minus 30 |
|---|---:|---:|---:|---:|---:|
| $S_s$ at minimum $q r_s=.315$ | .2102 | .2115 | .2128 | .2139 | +.00370 ± .00073 |
| $S_s$ below 1 | .4978 | .5026 | .5074 | .5120 | +.01423 ± .00057 |
| $S_s$ from 1 to 2 | 1.0477 | 1.0517 | 1.0555 | 1.0593 | +.01160 ± .00035 |
| $S_s$ from 2 to 3 | 1.1645 | 1.1615 | 1.1585 | 1.1555 | −.00888 ± .00029 |
| Charge below 1 | .04340 | .04279 | .04221 | .04165 | −.001749 ± .000020 |
| Charge at triangular reciprocal vectors | 1.328 | 1.334 | 1.341 | 1.347 | +.01944 ± .00163 |

The independent swap estimates of the first broad spin increase and 2–3 decrease are +.01304 ± .00068 and −.00920 ± .00042. The direct runs alone were too noisy to resolve the sub-1 slope. The curvature in the correlated sub-1 data is small but resolved, +.000083 ± .000019 on the middle contrast. It corresponds to gradually decreasing positive increments. There is no local maximum. A smooth transport path is itself restrictive. A different nodal family, especially one with an independent ordering parameter, could behave differently.

## Connected quadrupole and exchange controls

At 32, $N\langle|Q_{<3}-\langle Q_{<3}\rangle|^2\rangle$ was [1.922 ± .052 at 64](data/window64.json), 1.873 ± .031 at 128 and 1.842 ± .024 in the swap repeat. The corresponding exact free values are .896 and .890. Fluctuations are enhanced, with no growth of the scaled variance seen on doubling size. This is an equal-time measure, not a dynamical susceptibility.

For spin bond contributions $Q=\sum_{i<j}q_{ij}$ remove every pair of bonds sharing any particle with
$$
D=|Q|^2-\sum_i|\sum_{j\ne i}q_{ij}|^2+\sum_{i<j}|q_{ij}|^2.
$$
For balanced $m=N/2$ and mean spin and charge quadrupoles $s,c$, subtract the same expression evaluated on the mean bonds, $(1-4/N)|s|^2+|c+s|^2/[4m(m-1)]+|c-s|^2/(4m^2)$. This follows by assigning the identical means within each spin class. The [spectral contraction](order.py) was compared against explicit bond matrices. The resulting $N$-scaled connected sums at 32 were −.312 ± .049 and −.327 ± .035. They can be negative. This is a global subtraction and does not measure spatial decay. Small plug-in mean biases remain.

For an inversion-symmetric occupied sea per spin with indicators $n_k$, the [free covariance](exchange_cov.py) for nonzero half-grid momenta is
$$
C^0_{pq}=\delta_{pq} S_0(p)^2-
\frac{2}{N^2}\sum_{\eta=\pm1,k}
n_k n_{k+p+\eta q}(1-n_{k+p})(1-n_{k+\eta q}).
$$
To obtain it, act with the density pair on the filled sea and subtract its ground-state component. The remaining states have two holes and two particles. Matching transfers directly yields the diagonal product of available fractions. Crossing the particles reverses the sign and requires the same spin, giving two choices and the four occupancy factors. [Explicit Fock contractions](data/exchange.json) agree on all 81 entries at 26 electrons.

If $p$ exceeds every occupied difference, the two vacancy factors equal one whenever both occupations are one. Thus for a high and a low mode,
$$
C^0_{pq}=[S_0(p-q)+S_0(p+q)-2]/N .
$$
This equals the free charge-hole convolution in the high-to-low block within $10^{-18}$. Adding a separate negative Pauli numerator to that convolution would count it twice. The low-to-low denominator still differs. The last nonzero high-mode couplings are at 5.736 and 5.782 in the 120 and 128 grids. The finite cutoff is bounded by 3 plus the largest occupied difference. The exact free high twist contrast is zero, yet covariance regression gives imaginary −.000156 for 120 (11−01) and +.000170 for 128 (11−10). These provide null controls, not a unique additive subtraction for the interacting state.

The next discriminating comparison would give symmetry-breaking nodal states and the symmetric fluid independent optimizations in the same cells and twists. Measure the energy cost of constraining individual low spin modes and the spatial decay of connected disjoint bonds at multiple sizes. Neither the amplified variance nor the successful twist prediction establishes or excludes an intermediate phase.
