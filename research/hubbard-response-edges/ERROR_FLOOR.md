# A competing spin can disprove an optimistic forecast

**Follow-up, evaluated retrospectively.** The largest miss of the [frozen formula](GAP.md) led to a [spin scan](SPIN_SCAN.md) and a [finite-cell proof](CROSSINGS.md). A useful safeguard needs just a second variational energy. It can flag a forecast as impossible before solving for the reference energy.

Suppose the current variational state has total energy $E_2$ and the best available competitor has energy $E_c$ in the **same physical problem and allowed population**. The [nested spin trials](SPIN_SCAN.md) admit balanced representatives by total spin lowering. With L sites and ground energy $E_0$, put

$$
b=\max(0,E_2-E_c)/L,\qquad
\widehat\epsilon_{\rm checked}=\max(\widehat\epsilon,b).
$$

Since $E_0\le E_c$, the true error $(E_2-E_0)/L$ is at least b. Taking this maximum can only reduce or leave unchanged the absolute error of a nonnegative prediction and its multiplicative error when the true error is positive. If $b>2\widehat\epsilon$, the original forecast was too small by more than a factor of two. This does **not** upper-bound the error. Use exact Rayleigh quotients or valid bounds on their difference. A difference of noisy Monte Carlo point estimates does not provide a certified floor.

## Check on the original two-step solver

The competing parent column tries the optimized doublon factor at each nested spin before any Krylov step. The other column also allows two Krylov steps in each spin. We keep the target fixed at the error of the original single-product two-step solver. This does not predict the remaining error after switching to the better state.

| Cases | Original fit within a factor of two | With parent floor | With two-step floor |
|---|---:|---:|---:|
| Earlier 84 test | 79 | 79 | 80 |
| Later 108 | 96 | 97 | 100 |
| Combined 192 | 175 | 176 | 180 |

Across these 192 cases the two-step floor changed 30 estimates. On four cases the new lower bound by itself exceeded twice the old prediction. The largest **underestimate** fell from a factor of 5.106 to 1.760. The largest remaining error in either direction was a factor of 3.216, an overestimate. Mean absolute error went from .009826 to .009178 per site. The original forecast on the 108 was frozen before the solves. The extra floor was designed after seeing the misses. These comparisons use numerical small-cell energies and include three couplings per geometry.

On the periodic 4 × 3 six-electron example with $t'=-.3$, the forecast at $U=7$ was .005054 per site. The competitor alone put the error at least at .015438 to the precision shown. Its actual value was .020208. At $U=13$ the polarized parent already raises the forecast from .009860 to the full error of .050341 because this parent attains the [certified ground energy](CROSSINGS.md).

[All 273 rows](error_floor.csv) · [Metrics including development cases](error_floor_summary.csv) · [Run log](error-floor.log). Run [error_floor.py](error_floor.py) with the sibling small-cell directory present. It checks that the spin-zero start agrees, that all keys are unique, and that the original solver's errors against the numerical references do not get worse beyond rounding.
