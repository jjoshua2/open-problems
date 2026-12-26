# Independent check of the five Temple brackets

Run `python3 audit_archive.py` next to `archived.py` with Python 3.10 or later. The split archive and all four CSV paths can be overridden with `--archive`, `--intervals`, `--gaps`, `--records` and `--best`. No external libraries are required.

All ten rows in [archived.csv](archived.csv) and all five rows in [best.csv](best.csv) matched exactly. At 3×3 both versions tie. At 4×4 the final version wins at fields 1 and 2, and the coarse version wins at 3 and 3.5. The winner in each comparison gives both the higher lower bound and the lower upper bound.

## Excitation thresholds checked without an eigensolver

Treat the two earlier tables as proposals. For each problem let $l,u$ be the proposed ground endpoints and $g,g_+$ the proposed full and even gap floors. Before using the ground interval, certify the absolute lower thresholds $u+g_+$ on the second even eigenvalue and $u+g$ on the entire odd spectrum.

In the even sector, remove the aligned complementary pair in the Z basis for the two weak fields. At the other fields remove the X vacuum from the even-weight words. In either case the minimum on the retained subspace lower bounds the second even eigenvalue by interlacing. For the odd check retain every odd-weight X word. In X the transverse field contributes diagonal energy $h(2w-N)$ at weight $w$, and each open bond contributes a two-bit flip with coefficient $-1$.

For each retained Hamiltonian $B$ and threshold $t$, a Gauss–Seidel iteration with integer ceiling division proposes a strictly positive vector $v$. Its convergence is immaterial. The audit checks $(B-tI)v\ge0$ exactly. It suffices to check one row per orbit since the candidate is constant there and every geometric generator preserves the diagonal, the flip moves and the deletion. On the complete retained basis, the symmetric matrix $\mathrm{diag}(v)(B-tI)\mathrm{diag}(v)$ has nonpositive off-diagonal entries and nonnegative row sums. Its quadratic form is a sum of weighted squared differences and nonnegative diagonal terms. This certifies the threshold on the entire retained space without assuming the first excitation has a particular geometric symmetry.

## Direct residual check

The script reads the archived integers after verifying the SHA-256 of the concatenated parts. It reconstructs their orbits by walking generators and calculates diagonal energy by counting horizontal and vertical domain walls. For each normalized trial of Rayleigh energy $\mu$, the code sums squared residuals $M(t)=\lVert(H-t)\psi\rVert^2$ over orbit representatives with exact integer multiplicities.

The checks give $l<\mu<u<l+g<l+g_+$. Thus one even level lies below both certified thresholds, and every other level lies above $\mu$. With $t=l+g_+$, positivity of $(H-E_0)(H-t)$ on the even sector gives $E_0\ge t-M(t)/(t-\mu)$. This lower bound exceeds $l$, and the trial energy is below $u$. The interval and both gap floors used in the diagnostics now follow. This check does not need the earlier lower-bound calculation or any upper bound on excited energies.

For either threshold $t=l+g$ or $t=l+g_+$, only the ground component contributes positively to the expectation of $t-H$ in these even trials. Cauchy–Schwarz gives ground probability at least $(t-\mu)^2/M(t)$. At $t=\mu$ the same residual sum gives the variance. All comparisons, including the coarse/final rankings, use rational arithmetic.
