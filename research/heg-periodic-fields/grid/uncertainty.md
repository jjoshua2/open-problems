# Direct-chain uncertainties for the capped fluid and crystal

Run from `research/heg-periodic-fields` after generating the production banks. This example uses frozen fluid repeats and the two earlier crystal jobs per twist. It requires their large local NPZ files. Replace the bank names with the matched local fits for the new grid.

```bash
source grid/env.sh
nice -n 18 python3 - <<'PY'
from uncertainty import summary, contrast
g = [summary(["gridFrozen" + t]) for t in ("10", "11")]
c = [summary([k + "WC128t" + t for k in ("new", "echo")]) for t in ("10", "11")]
r = contrast(*g, *c)
print(r["E"], r["ELagSE"], r["EBlockSE"], r["warnings"])
print(r["byTwist"])
PY
```

[uncertainty.py](uncertainty.py) imports only NumPy and the standard library. The reader uses the direct layouts of [sample2.py](../day/sample2.py) and [gas.py](../day/gas.py). Each key names a work/day/NAME.npz bank and day/data/NAME.json sidecar. Entries in a summary must share size, density, final twist, spin, fit, parameter vector and occupied fluid orbitals. Keep training banks outside these lists. Units for all energy outputs are µHa/e. The original kernels already include $10^6/(2Nr_s^2)$ in the kinetic energy and $10^6/(Nr_s)$ in the scaled potential. No extra density factor is applied here.

## Values and uncertainty

The output fields E, kinetic, balance, pinBalance and bound each give [estimate, chain SE]. The first three use the signed translation weights, with unit weights for a homogeneous gas. Balance is the endpoint Laplacian kinetic estimate minus the endpoint gradient product. The last two use unit weights at the pinned coordinates. The bounded score diagnostic suppresses the leading nodal pole. Keep the raw diagnostic since the bounded field tests a different identity. At a generic fermion node the raw gradient-square diagnostic can have divergent variance.

Write $A_j=\sum w_i Y_i$ and $B_j=\sum w_i$ over the draws in job $j$. The pooled estimate is $R=A/B$ from summed numerators and denominators. A chain's signed norm can fluctuate. Averaging ratios per chain would change the estimate. The calculation assumes the same weight convention across jobs.

For job $j$ with $m$ equal-length chains, delete chain $k$ with totals $a_k,b_k$ and restore the job's original mass. Use

$$
R_{j,-k}=\frac{A+(A_j-ma_k)/(m-1)}{B+(B_j-mb_k)/(m-1)},\qquad
\widehat{\mathrm{Var}}(R)=\sum_j\frac{m_j-1}{m_j}
\sum_k(R_{j,-k}-\overline{R}_{j,-\cdot})^2 .
$$

A bar here averages over the deleted chains within a job. The calculation includes numerator and denominator covariance. Errors are conditional on the fixed trial and independence of the chains. Means and chain jackknife errors are rebuilt independently for each job and compared to the archived values.

Use $z_i=w_i(Y_i-R)/\bar w$, with the mean weight across all draws, for the additional sensitivity checks. For $M_j$ draws from job $j$, $M=\sum_j M_j$, and estimated long-run influence variance $\Omega_j$, the resulting SE is $\sqrt{\sum_j M_j\Omega_j}/M$.

- **ELagSE** uses zero-padded FFT autocovariances centered once per job. No correlation crosses a chain boundary. At lags below half a chain, form $\Gamma_k=\gamma_{2k}+\gamma_{2k+1}$ from biased autocovariances, take the running minimum, truncate at the first nonpositive pair and estimate $\Omega=2\sum_k\Gamma_k-\gamma_0$. Floor this estimate at $\gamma_0$. This initial monotone sequence is a sensitivity check, especially when the update composes several kernels. The atLimit flags mark cases still positive at the lag cutoff.
- **EBlocks** maps target sizes, as strings, to nonoverlapping block SEs. The dyadic targets start at four and stop at half the shortest chain or below. For target $b$ partition each chain of length $t$ into $\lfloor t/b\rfloor$ nearly equal contiguous blocks. For $J$ total blocks in one job with lengths $l_h$ and influence sums $U_h$, use $\Omega=(J-1)^{-1}\sum_h (U_h-l_h\bar z_j)^2/l_h$. This retains all draws. **EBlockSE** takes the largest value over target lengths. It measures sensitivity to time scales and has no calibrated confidence coverage.
- **diagnostics** gives the block curve, lag error, influence variance, autocorrelation factor and effective draws per second per observable. The pooled factor is the draw-weighted long-run variance divided by the draw-weighted within-job variance. The job autocorrelation arrays follow the order in fields. **ESS** is the signed weight fraction $\bar w^2/\overline{w^2}$, separate from time autocorrelation. Weight and absolute energy influence tails are the 95th, 99th, 99.9th percentiles and maximum. Seconds sum job wall times. Peak KiB takes the largest recorded job peak.
- **starts** compares the even and odd initializations within chain pairs. **time** compares the first and second halves of each chain. Both report linearized differences using $z_i$, combined by draw share with independent job errors. For exactly two jobs, **repeat** gives the second direct estimate minus the first. Inspect individual jobs since opposite shifts can cancel.

## How to read a contrast

The four inputs to contrast are polarized gas at final twists 10 and 11 followed by polarized crystal at 10 and 11. The internal twist flags are 0 and 1. Negative E favors the gas. **byTwist** reports matched gas minus crystal estimates. The main result uses equal twist weights irrespective of draw counts,

$$
D=\tfrac12[(E_{g,10}-E_{c,10})+(E_{g,11}-E_{c,11})].
$$

For any coefficient vector $h$ the conditional SE is $\sqrt{\sum_i h_i^2 s_i^2}$, with $s_i$ from the corresponding independent inputs. Block curves use sizes common to the inputs. EBlockSE combines each input's individual maximum in quadrature. **twist11Minus10** is the difference of the two gas-minus-crystal contrasts. These sums assume disjoint draws. Shared training uncertainty, finite-size effects and choice of variational family remain outside these errors.

## Validity and limits

The reader rejects repeated seeds or duplicate coordinate paths, malformed float64 arrays, invalid jobs, stationary charge chains, nonpositive pooled or jackknife norms and inconsistent saved statistics. Charge movement uses two first-star powers $|\rho_q/N|^2$, invariant under translations and particle permutations. It records counts and longest consecutive holds in saved intervals. A mobile job can still remain in one basin. A path digest catches exact reuse only. Use [bankcheck.py](../day/bankcheck.py) separately to reevaluate coordinates against the current kernels and Fourier coefficients.

The warnings list flags discrepancies of at least three chain standard errors in kinetic identities and splits, less than 20 percent charge movement on any chain, negative chain norms and a saturated autocorrelation window. These flags are exploratory. They never remove samples. Check the full block curves, lag errors, weight tails, run-to-run differences and both twists before assigning a sign. A finite-cell crossing alone cannot establish melting.
