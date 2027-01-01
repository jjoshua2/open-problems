# Reproducible integration bounds

Run `python3 -B enclose.py 1024` with assertions. [Output](enclose.txt). The non-rational displayed values for the trace sum $T$ and RMS are diagnostics. The endpoints on the final line use only integers and fractions. This bounds the integral in [the theorem](THEOREM.md), conditional on the same positivity of $B$.

Use $K^2$ equal cells centered on the grid in reciprocal coordinates, $S=2^{56}$, and $R=\lfloor 2K/5\rfloor$. Keep $m=i^2+ij+j^2\le R^2$, excluding zero, so both indices have absolute value below $K/2$. The triangular spacing is $a=(4/3)^{1/4}$. Sixfold symmetry gives the constant matrix $\sum h=T I/2$, $T=\sum r^{-3}$. The retained scalar coefficients are rounded down on the $1/S$ grid via fourth roots of rationals. For the tail of $\sum r^{-p}$ beyond $\rho=aR$ integrate over the disjoint unit-area Voronoi cells of the tail sites, each contained within radius one of its center. Lower and upper bounds respectively are

$$
 2\pi\int_{\rho+1}^\infty r(r+1)^{-p}dr,\qquad
 2\pi\int_{\rho-1}^\infty r(r-1)^{-p}dr .
$$

The script uses the upper radius for the lower estimate and conversely. $\pi$ is bracketed by alternating arctangent series in Machin's identity. The bound `dc` encloses the per-entry error in the constant diagonal.

For the oscillatory part, orthogonality on the grid and averaging over the uniform offset inside cells bound the retained mean squared Frobenius change by
$$
 \frac{5\pi^2}{3K^2}\sum_{\rm kept}r^{-6}(i^2+j^2).
$$
Indeed $\|h\|_F^2=5r^{-6}$ and $|e^{it}-1|\le |t|$. Compare *first* to the continuous retained sum. The omitted oscillatory tail has mean square $5\sum_{\rm tail}r^{-6}$ by Parseval. For the **sum** of these two errors the cross term need not vanish because the cell-center evaluation has aliases. Use the triangle inequality on the two RMS errors separately.

The integer FFT represents complex values scaled by $S$. Each initial component error is at most $3/S$ by the explicit entries of $3\widehat v\widehat v^t-I$. For the off-diagonal the rounded radial coefficient already includes $\sqrt3$. Twiddles use the lower angle and degree 40 Taylor sums on $[0,\pi]$. The angle error is at most $2/S$, the remainder at most $1/S$ per component, and flooring costs at most $1/S$. Thus complex error is at most $6/S$. The exact partial sums are bounded by $2T<18$ by the butterfly representation as sums over subsets. The next maximal complex error from $e$ is bounded by $(2+6/S)e+110/S$ including multiplication rounding. Take real parts after both transforms. The pointwise Frobenius error is at most twice this final bound.

Diagonalize the resulting symmetric matrix per grid point, rounding by integer square root and integer division (eigenvalue error below $2/S$). In the same eigenbasis replace each eigenvalue by its rounded version clipped below at $\lfloor S/100\rfloor/S$. Call the resulting positive step function $Y$. The RMS error from this last operation is bounded by `sqrt(err/(S*S*K*K))`. Add all RMS bounds. With eigenvalues $\lambda_i$ of $B$ and $\mu_j$ of $Y$ and squared eigenvector overlaps $w_{ij}$, the trace difference is the sum of $w_{ij}(\lambda_i-\mu_j)/(\sqrt{\lambda_i}+\sqrt{\mu_j})$. Cauchy–Schwarz over indices and cells bounds the absolute integrated difference by

$$
 \left(\int\|B-Y\|_F^2\right)^{1/2}
 \left(\int\mathrm{tr}(Y^{-1})\right)^{1/2}.
$$

The script rounds the inverse trace upward, brackets the integrated square roots and divides by the positive interval for $2\pi^{3/4}$.
