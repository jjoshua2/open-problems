# Parity reverses the gap comparison on a 4×4 Ising square

On the open 4×4 square, raising the field from 1 to 2 increases the [full gap](README.md) by a factor of 4,974.59. **The gap within even parity falls by at least 0.163040** over the same step. It rises again at 3 and 3.5. These are strict comparisons at discrete fields on this finite square. They do not locate a critical point or establish a continuous trend.

This matters for validating trial states. At h = 1, an exactly even trial with excess energy at most 0.000002425 per site has ground probability above 99.9985%. An unrestricted state at the same tolerance can have only 50% ground probability. The nearly degenerate odd partner accounts for the difference. A state symmetric only in its average magnetization need not be supported in the even sector.

## Bounds on the first excitation within even parity

Use the [same source geometries](sources.csv), open edges and total Pauli units as [the parity calculation](README.md). Let E₀ be the ground energy and E₁⁺ the second eigenvalue of H in the sector with global spin reversal +1. Define Δ⁺ = E₁⁺ − E₀. The two lower bounds use different deleted vectors.

| Side | h | Delete aligned cat | Delete X vacuum | Upper on Δ⁺ | Sufficient excess per site for 99% ground weight, even |
|---|---:|---:|---:|---:|---:|
| 3 | 0.5 | **3.649335** | 0.152629 | 3.900913 | 0.00405481 |
| 4 | 1 | **2.624142** | 0.056491 | 3.719785 | 0.00164008 |
| 4 | 2 | 0.406668 | **1.324542** | 2.461102 | 0.00082783 |
| 4 | 3 | 0.063205 | **5.261819** | 5.708890 | 0.00328863 |
| 4 | 3.5 | 0.039754 | **7.355629** | 7.701135 | 0.00459726 |

Use the larger floor. Choosing the same basis throughout can cost over two orders of magnitude. The final column rounds 0.01 times that floor divided by the site count down. It assumes an upper bound on the actual excess energy. A sampled central estimate alone gives no such guarantee.

For a normalized state with total energy ≤ U and odd-sector weight at most p, the ground probability obeys

$$
P_0 \ge 1 - \frac{U-E_{0,\mathrm{lo}}}{g_+}
             - p\left(1-\frac{g}{g_+}\right),
$$

where g and g₊ are the certified lower bounds on the full gap and Δ⁺, respectively. This follows by separating even excited weight from odd weight and using g₊ ≥ g. One may take p = (1 − ⟨∏ᵢ Xᵢ⟩)/2 if that expectation is known exactly. With uncertain parity, use an upper bound on p. The unrestricted bound from the [first analysis](README.md) also applies. Take the better of the two.

## Why one deletion works

Take any unit vector r in the even sector. The span of the first two even eigenvectors contains a nonzero vector orthogonal to r. Its Rayleigh quotient is at most E₁⁺. Thus a lower bound on the minimum in r⊥ also lower bounds E₁⁺. We use two coordinate choices in which the remaining matrix B has nonpositive off-diagonals.

* In Z, use normalized pairs of a configuration and its bitwise complement with a plus sign. Each spin flip moves between pairs with amplitude −h. Delete the pair of all-up and all-down configurations.
* In X, the even sector consists of words of even Hamming weight. Edge terms flip two bits with amplitude −1. Delete the all-zero word.

For a strictly positive vector v on retained coordinates, B ≥ m I if Bv ≥ mv entrywise. Indeed, with D = diag(v), the symmetric matrix D(B − mI)D has nonpositive off-diagonals and nonnegative row sums. It is a weighted graph Laplacian plus a nonnegative diagonal. This works even on disconnected minors. Subtract the upper endpoint for E₀ from [intervals.csv](intervals.csv).

For the upper bound use two even vectors a,b. Check positivity of the 2×2 Gram matrix G and of (E₀,lo + u)G − K, where K is H on that same pair without orthonormalizing. Every vector in their span then has energy below E₀,lo + u, proving Δ⁺ ≤ u. No assumption about the spatial symmetry of the lowest even excitation enters either direction.

## Replay and limitations

From this directory with Python 3.10+, NumPy and SciPy, first reproduce [the ground intervals](README.md). Then run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python even_gap.py > even_replay.csv
diff -u even_gap.csv even_replay.csv
python audit_even.py
```

[Integer outputs](even_gap.csv) use units of 10⁻⁶ except for side and field. [Primary code](even_gap.py) uses D4 orbits to propose vectors. It lifts them to the full even sector and performs 262,646 retained-row comparisons and ten two-dimensional Ritz tests over both bases. [Separate replay](audit_even.py) checks the combined lower and upper endpoints without D4 reduction, using an independent matrix construction. For the two weak-field points it checks all Z configurations except the two aligned ones in the lower test. This enlarges the subspace and still gives the needed lower bound. Upper vectors in Z are symmetrized and checked for parity. In X both tests use every even word except for the vacuum deletion in the lower test. Only the witness proposals use floating point. Final inequalities use Python integers.

Both calculations depend on the previously checked ground intervals. The even bounds are enclosures, not exact excited eigenvalues. This is a finite-state diagnostic, with no change to ground energy records, verifier outputs or leaderboard entries.

## Application to original states

[Ten archived integer trials](applied/ARCHIVED.md) retain the expectation of H² as well as H. Their variances and these even-sector thresholds tighten all five ground intervals. Both older and final witnesses matter.
