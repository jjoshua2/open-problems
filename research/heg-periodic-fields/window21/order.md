# What moved on the square?

The four-shell liquid lowers energy slightly beyond the same-budget original-basis refit. Does it simply raise a triangular peak? On the held-out chains it increases charge power on squared shell 25, decreases it on 26, and slightly *decreases* the raw disjoint sixfold correlation. The angular change weakens on removing twofold leakage. This is a finite-cell response to a fitted state change at fixed size, density, spin and boundary. It is no evidence for a thermodynamic phase between liquid and crystal.

[Controls](data/orderCheck.json) · [Ordinary](data/order2.json) · [Gradient guide](data/order3.json) · [Combined](data/orderSummary.json) · [Implementation](order21.py)

## Exact exchange control

In scaled coordinates $L^2=\pi N$ and $k=2\pi h/L$ with integer $h$. Use the filled polarized disk $F=\{n\in\mathbb Z^2: |n|^2\le5\}$ with exactly 21 members. Define $S_h=\langle|\sum_j e^{ikX_j}|^2\rangle/N$. For nonzero $h$ the free result is $1-|F\cap(F+h)|/N$.

For the four-body observable below we need an ordered distinct sum of Fourier factors. Expand the free determinant of the one-body projector on $p$ points. Each permutation contributes its sign times a product of counts, one per cycle. A cycle with nonzero net wavevector contributes zero. For an ordered closed cycle, start with a filled wave and count choices for which every partial sum along the cycle keeps it in $F$. Integrating over the positions enforces precisely these momentum matches between adjacent projectors. With $p=4$ use waves $(h,-h,g,-g)$. Reversing either ordered bond leaves the sum unchanged, so the product of cosines has the same total as the ordered exponential. This works in any dimension with the appropriate finite occupied set. Verify on all 715 configurations of four fermions on a 13-site ring using actual squared determinants, including repeated waves and a nonclosing cycle. Seven tests pass to absolute tolerance 2e−12.

## Paired response

We reuse replicas 2 and 3 of the original refit and star. For each replica, both ensembles supply the two-sided balance weights. Check the four masses of every chain against its earlier energy card. Delete complete chains, refit the relative normalization, then average both independent laws equally. Error bars are chain standard errors. The summary also gives maximum block, integrated, start and time errors. No new optimization follows the measurement.

| Squared shell | Free | Original refit | Four shells | Four shells minus refit |
|---|---:|---:|---:|---:|
| 1 | .23810 | .049629 ± .000087 | .049637 ± .000087 | +.0000077 ± .0000016 |
| 17 | .90476 | .993900 ± .000812 | .992120 ± .000810 | −.001780 ± .000020 |
| 20 | .95238 | 1.33667 ± .00115 | 1.33918 ± .00116 | +.002508 ± .000026 |
| 25 | 1 | 1.53673 ± .00109 | 1.54007 ± .00110 | +.003340 ± .000024 |
| 26 | 1 | 1.37033 ± .00112 | 1.36448 ± .00111 | −.005849 ± .000030 |
| 25 axial | 1 | 1.53630 ± .00195 | 1.54274 ± .00196 | +.006440 ± .000042 |
| 25 oblique | 1 | 1.53695 ± .00123 | 1.53874 ± .00123 | +.001790 ± .000028 |

Even with a common coefficient on all six unsigned directions of 25, the two axial representatives of $(5,0)$ respond much more than the four representatives of $(4,3)$. They are different symmetry orbits. A falsifiable next fit is to split only those orbits, then transfer the *same physical radii* and compare the sign of the anisotropy in a different cell. Holding the integers fixed as $N$ grows would move the physical wavevector toward zero.

## Connected disjoint angular moments

For each of shells 17, 20, 25 and 26 use one of each $\pm h$ and equal total weight $1/4$ per shell. With $c_h=e^{im\phi_h}$ define the symmetric bond
$$B_{ij}=\sum_h w_h c_h\cos(k_h\cdot(X_i-X_j)).$$
For $m=2,6$ the mean is zero by the quarter-turn sign. A rotation check on actual amplitudes of both trials agrees within 1e−7 in log magnitude. Subtract all coincident and incident bonds in the product of the two bond sums. Writing $B=\sum_{i<j}B_{ij}$ and $b_i=\sum_{j\ne i} B_{ij}$ gives
$$D_m=\frac4{(N)_4}\left\langle |B|^2-\sum_i|b_i|^2+\sum_{i<j}|B_{ij}|^2\right\rangle.$$
The intersection term restores the double subtraction of an identical edge. This equals the mean over ordered disjoint products $B_{ij}\overline B_{kl}$. It is connected here because both one-bond means vanish. Direct enumeration of all 143,640 ordered quadruples on one configuration agreed to 1e−14. Disjoint does not imply spatially distant.

On the square $m=6$ and $m=2$ transform the same way under a quarter turn. For the last row remove the weighted projection of $c_6$ onto both $c_2$ and $c_{-2}$, then renormalize. The coefficients are .22505 and −.19639 with residual norm .96302. This removes linear overlap of the probes in direction space. It does not restore continuum rotational symmetry.

| Moment × 10⁶ | Free | Original refit | Four shells | Difference |
|---|---:|---:|---:|---:|
| $D_2$ | −.6241 | 8.757 ± .242 | 8.741 ± .242 | −.01590 ± .00537 |
| $D_6$ | −.00699 | 38.133 ± .605 | 38.038 ± .603 | −.0956 ± .0145 |
| $D_{6,\perp}$ | .06912 | 36.563 ± .615 | 36.521 ± .614 | −.0421 ± .0147 |

The orthogonalized change is about 2.87 standard errors before multiplicity. For melting, a more decisive observable would retain the same windows in physical $q r_s$ and separate bond midpoints in real space across sizes and twists. Compare both the scaled amplitude and its decay. This fully polarized state has no independent spin-order signal.

## Repeat

Use the native environment and the two existing longControl bank pairs from [replay](replay.md). The last command works with the compact outputs alone. The two-bank-law calculation took 169 s wall and 430,740 KiB peak RSS.

```bash
source flex24/env.sh
export PYTHONPATH=range12:$PYTHONPATH
run_heg window21/order21.py test
run_heg window21/order21.py 2 3
python3 -B window21/order_reduce.py
```
