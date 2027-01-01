# Independent check of the harmonic integral

**Pass, conditional on the positive semidefinite symbol in [THEOREM](THEOREM.md).** For the normalized reciprocal torus the integral gives
$0.810214387 < b/(2\pi^{3/4}) < 0.817203419$ in the stated Hartree per electron convention. This check covers [the integration argument](ENCLOSURE.md) and [its implementation](enclose.py). It assumes the symbol and its positivity and does not establish the many-body limit.

In a separate directory I ran `python3 -B enclose.py 1024` with assertions, Python 3.12.16. The process exited zero after 50.85 CPU seconds with peak RSS 577,920 KiB. The entire output matched [enclose.txt](enclose.txt) byte for byte.

| Item | SHA-256 |
| --- | --- |
| enclose.py | `73b0cbdd6114718c7688825cbf0b2ee3744f5f592c01d31becba3af4c52660bd` |
| Replay output | `0f5b4c7d6cb4bdd90f4dd60ab94fa905d5cab99175e0da265bdad5c855c109ff` |

## Inequality and code checks

1. The physical vector is $a(2i+j,\sqrt3j)/2$. The cell has area one and covering radius $a/\sqrt3<1$. The symmetric sum of $h$ commutes with the sixty-degree rotation and has trace $T$, giving $TI/2$. The union of omitted Voronoi cells contains the exterior of $\rho+1$ and lies outside $\rho-1$, up to ties. Substituting $u=r\pm1$ in the two integrals gives the code's $\rho\pm2$ limits and opposite signs for the second terms. Both fourth-root floors and the Machin interval round outward where used as bounds.
2. Since $4m\ge3\max(i^2,j^2)$, every retained frequency has a distinct residue pair. Negative Python indexing maps to exactly those residues. The symmetric frequency set turns the complex sum into the cosine sum with no extra factor. For each fixed cell offset grid orthogonality removes all distinct retained frequencies in the squared error. The offset covariance is $I/(12K^2)$, giving the factor $\pi^2/(3K^2)$ before the squared matrix norm. The continuous tail uses Parseval separately. Adding the two RMS bounds preserves possible alias correlations.
3. The fourth powers of $r^{-3}$ and $\sqrt3 r^{-3}$ are $27/(64m^6)$ and $243/(64m^6)$. Diagonal angular factors have modulus at most two. With $\sqrt3$ absorbed, the mixed factor has modulus at most $\sqrt3/2$. One final floor thus fits within the $3/S$ entry allowance even for negative entries. The Taylor recurrence alternates signs in pairs, and on the angle range the component remainder is bounded by $\pi^{41}/41!$. Including angle and floor errors gives complex error at most $4\sqrt2/S<6/S$.
4. Both radix-two transforms are unnormalized with a common output transpose. One can label the cells in that order. In either pass each exact partial sum combines disjoint original supports with unit phases, so its modulus is below $2T<18$. Multiplying the root error by 18 and adding complex rounding costs at most $(108+\sqrt2)/S$. The two input errors contribute at most $(2+6/S)e$. Twenty stages and four matrix entries give the stated $2e_{20}$ Frobenius allowance.
5. In each eigenvalue the discriminant root floor contributes less than half a grid unit and the final division less than one. Clipping in the same basis therefore costs at most $(w-v+2)/S$. For the squared overlaps, row and column sums are one and $\sum_{ij} w_{ij}(\lambda_i-\mu_j)^2=\|B-Y\|_F^2$. The squared reciprocal denominator is at most $1/\mu_j$ even at $\lambda_i=0$. Thus the inverse trace of the clipped matrix suffices. The integer sums divide by $SK^2$ for trace and inverse trace and by $S^2K^2$ for the squared correction. The upper trace adds $2/S$ for two roots. The positive numerator permits division by the opposite denominator endpoints, with the final integer floor and ceiling in the correct directions.

## Separate endpoint calculation

This second check uses just the three integers from the replay. It recomputes the retained moment by upward rounding $m^{-3}$ directly, bounds the diagonal error by a quarter of the full $T$ interval width plus one floor unit, and eliminates the last roots by fourth powers. The independent $\pi$ bracket uses $\arctan(1/2)+\arctan(1/3)=\pi/4$. All assertions passed without reading the floating-point diagnostics.

```python
from fractions import Fraction as F

K, S, R = 1024, 2**56, 409
p, q = F('3.141592653589793'), F('3.141592653589794')
A = sum(F(4*(-1)**k,(2*k+1)*d**(2*k+1))
        for d in (2,3) for k in range(32))
assert p < A and A+F(8,65*2**65) < q
l, h = F('439.4991021158'), F('439.4991021159')
assert (l+F(R,S))**4 < F(4,3)*R**4 < (h-F(R,S))**4
a6inv = F('0.64951905283833')
assert a6inv**2 > F(27,64)
N, U, D = 0, 0, 10**20
for i in range(-511,512):
    for j in range(-511,512):
        m = i*i + i*j + j*j
        if 0 < m <= R*R:
            N += 1
            U += (i*i+j*j)*(-(-D//m**3))
assert N == 606846
assert 5*q*q*a6inv*U/(3*K*K*D) < F('.01023524992')**2
x, y = l-2, h+2
dt = F(N,S) + q*(2/x+1/x**2) - p*(2/y-1/y**2)
assert 2*(dt/4+F(1,S))**2 < F('.000057505')**2
assert 10*q*(1/(4*x**4)+1/(5*x**5)) < F('.00001465506')**2
e = F(3,S)
for _ in range(20):
    e = (2+F(6,S))*e + F(110,S)
assert 2*e < F('.00000000329')
W = K*K*S
t = F(290162402524328218740885,W)
assert F(181662532175077726381588,W) < F('1.5505752463')**2
assert F(588558280025037731378478418358795,S*W) < F('.00032878730')**2
rms = sum(map(F, ('.01023524992','.000057505','.00001465506',
                  '.00000000329','.00032878730')))
loss = rms*F('1.5505752463')
assert (t-loss)**4 > 16*q**3*F('.810214387')**4 and t > loss
assert (t+F(2,S)+loss)**4 < 16*p**3*F('.817203419')**4
```

As a diagnostic I also rebuilt the three component transforms from Cartesian coordinates in binary64 with NumPy 2.3.5, using `fft2` and `eigvalsh`. At the midpoint diagonal 4.44637288202939, 3,416 eigenvalues were below 0.01. The grid averages of clipped square-root trace, inverse trace and squared clipping distance were 3.840267421758916, 2.404283594280127 and $1.081010833293207\times10^{-7}$. Each differs from its normalized integer counterpart by less than $2\times10^{-13}$. Only the integer and rational bounds enter the enclosure.
