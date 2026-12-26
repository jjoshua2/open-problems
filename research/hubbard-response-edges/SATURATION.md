# Saturation on a 4×3 Hubbard torus

**Finite-cell, computer-assisted result, 26 December 2026.** Six electrons, periodic 4×3, nearest hopping 1, both diagonal hoppings p, on-site repulsion U. Energies here are total. The [zero-residual miss](RIVAL.md) in a test of an [error predictor](BLOCKS.md) led to two results.

* At **p = −7/20**, the ground spin changes twice as U increases from zero. There is exactly one ground multiplet in each open region and exactly the two indicated multiplets at each transition.
* For **every −7/20 ≤ p ≤ −3/10**, [a piecewise rational function](sat_functions.csv) encloses the saturation threshold with absolute width **10⁻¹⁴ in U**. This threshold increases strictly and is strictly convex. For U ≥ 7, spin 2 wins below that curve and spin 3 above it. At equality both win. At smaller U the same curve still determines when spin 3 wins. The [subsequent first-curve proof](FIRST_CURVE.md) determines the lower-spin boundary throughout the same interval.

| p = −7/20 | Strict lower U | Strict upper U | Spins at equality |
|---|---:|---:|---|
| First crossing | 3.07082361282364 | 3.07082361282365 | 0 and 2 |
| Saturation | 6.06429593834299 | 6.06429593834300 | 2 and 3 |

At U = 6 the ground spin really is 2. The old [integer trial](rival.py) excluded spin 3 only up to 6.0637961368. The first transition at the other endpoint, p = −3/10, is [4.80578755084](CROSSINGS.md). Neither calculation assigns spins to the 6×16 or 6×32 entries.

## Use the curve

From this directory, `python sat_uniform.py -0.35 -1/3 -0.325 -0.30` takes exact decimal or fractional input and prints outward-rounded endpoints using the Python standard library. The function `bracket(p)` returns fractions. Supply a string or a Fraction for exact decimal input. No eigensolver is needed to query the file.

| Diagonal hopping | Saturation U, rounded |
|---:|---:|
| −0.350 | 6.064295938343 |
| −0.340 | 6.867764447537 |
| −1/3 | 7.464193767604 |
| −0.325 | 8.291030778349 |
| −0.320 | 8.837294063761 |
| −0.310 | 10.065060761873 |
| −0.300 | 11.514947026562 |

Joining just the two endpoint transitions gives 8.78962 at the midpoint, **0.49859 too high**. At **U = 8**, the change occurs strictly between **−0.327822043592751 and −0.327822043592750**. More negative hopping favors spin 3 on this interval. [Inverse bounds for U = 7 through 11](sat_inverse.csv) include both signs of the crossing through the monotonicity check below.

## Integer exclusions

We follow the [earlier block construction](CROSSINGS.md). At fixed particle number, every spin multiplet contributes one vector to the balanced space. The 48,400 configurations split into 16 simultaneous sign blocks of translation by two in x, reflection of x, reflection of y, and spin-list exchange. Use zero-based block numbers. The ground spins of interest have fixed witnesses in 0 (++++) for spin 0, 6 (+--+) for spin 2, and 7 (+---) for spin 3. Write F = −10 + 4p. The saturated vector f has energy F and no double occupancy. Its spatial orbitals fill the six lowest free levels [listed here](RIVAL.md).

Let B be one signed integer orbit basis, W = BᵀB its diagonal metric and k the double occupancies. Write H = T + UD. To prove a lower floor C at −7/20, test

    Bᵀ(20T)B + 20 W (U diag(k) − C I) + q qᵀ > 0.

Use scale 10 at −3/10. Usually q = 0. With a pin q = Bᵀv divided by the gcd, the strict floor holds on the orthogonal complement of v. At most one eigenvalue can lie at or below C. That eigenvalue must be simple and have the pin's spin by commutation with total spin squared. With v = f and C = F, equality holds on f and the entire remaining block lies above F.

Floating Cholesky suggests a triangular factor Q rounded after multiplying by 2³⁹. The [integer checker](integer_gram.cpp) clears denominators and tests strict diagonal dominance with positive diagonal of the exact residual 2⁷⁸ times the matrix minus QQᵀ. It checks input sizes and uses signed 128-bit accumulators. Only positive margins pass. Between endpoints interpolate the floors on their common subspace by affinity. An unpinned floor works on any smaller subspace. A floor also persists at larger U since D ≥ 0.

## Covering all U at p = −7/20

The entries below refer to the [16 tests at U = 6](sat_gram.csv) and [35 below 6](sat_interval.csv). The stored c is −20 times the floor.

| U | Floor | Exceptions or restricted test |
|---:|---:|---|
| 0 | −12.9 | Non-strict on the complement of the unique spin-0 closed shell. Its energy is −13.2 and the first promotion costs .3 |
| 2 | −12 | Pin 0 only |
| 3 | −1505/128 | Block 6 alone, unpinned |
| 25/8 | −3753/320 | Block 0 alone, unpinned |
| 7/2 | −11.55 | Pin 0 and 6 |
| 4 | −11.5 | Block 0 alone, unpinned |
| 6 | −11.4 | Pin 7. In block 6 use −11.35 with pin 6 |

Each stored integer trial has an affine Rayleigh quotient. [Exact margins](sat_lines.csv) compare each against its assigned line at both ends.

1. From 0 to 2 the early trial lies below the common line. From 2 to 3 the singlet trial lies below the line from −12 to −1505/128, the lower of the applicable floors. Only the spin-0 direction can win.
2. From A = 3 to B = 25/8, the singlet trial lies below C(U) = −12 + .3(U−2). Only minima of blocks 0 and 6 can win, with spins 0 and 2 respectively. The special floors at A and B and the two trials give opposite orderings. By concavity, all secants of the block-0 minimum on this interval have slope at least (−11.5 − singlet(B))/(4−B) > .25696. All secants in block 6 have slope at most (middle(A)+12)/(A−2) < .246992. The difference increases strictly, so there is one crossing.
3. On [B,4] the middle trial lies below the block-0 chord to −11.5 and the other floors through −11.6625, −11.55, −11.52 at B, 3.5, 4. On [4,6] the trial at six lies below the line from −11.52 to −11.4. Only spin 2 wins.
4. From 6 on only the fixed saturated level and the block-6 minimum can win. The second eigenvalue in 6 exceeds −11.35. The block minimum is nondecreasing and concave, and crosses strictly from below to above F. A constant interval at F followed by an increase would contradict concavity.

For the sharp [crossing brackets](sat_crossings.csv) we use exact rational moments of rounded integer vectors. If the second eigenvalue is at least C and the trial mean μ is below C, the minimum is between μ − variance/(C−μ) and μ. Use C(U) from step 2 for the early pair and −11.35 for the final crossing. [Full-space checks](sat_audit.log) reproduce every endpoint sign without reduced-coordinate moment formulas.

## From two points to the full saturation curve

Set t = 20p + 7 in [0,1], so F = (t−57)/5. Here t is an interpolation parameter and the nearest hopping remains 1. At t = 1 the [right endpoint tests](sat_right.csv) give a floor of F on all blocks except 6 and the known saturated direction at U = 9. The [extra block-6 test](sat_curve_pin.log) gives F + .05 on the spin-2 pin complement. These match the t = 0 tests at U = 6. Interpolation and monotonicity give the same exclusions for **U ≥ 6 + 3t**.

For U ≥ 7 below that line, the remaining triangle has corners (t,U) = (1/3,7), (1,7), (1,9). Interpolate the common floors F, −11.3, F at the respective corners except for the spin-2 pin. A single trial, the first stored knot vector, lies below them by at least .02399, .11145 and .06239 respectively. The spin-3 direction at the corners is included with a non-strict floor. This proves the stated spin assignment throughout that triangle.

In block 6 write R = 20(H−FI) = X+tY+UZ. Its second eigenvalue exceeds 1 above the line. For a nonzero trial v write n = ⟨v,(X+tY)v⟩ and d = ⟨v,Zv⟩ in the W metric. When d > 0, the trial gives a lower bound L = −n/d on saturation. We certify **L > 6 + 3t** and, at U = L + 10⁻¹⁴, **⟨Rv,Rv⟩ < ⟨v,Rv⟩**. Some eigenvalue must then lie in (0,1). Because all except the first exceed 1, the minimum is strictly positive. Thus the transition lies in [L,L+10⁻¹⁴). At any smaller U below the line, the same trial still beats F. At equality exactly the spin-2 and spin-3 multiplets win.

The 65 rounded integer vectors are [part 0](sat_vec0.npz), [part 1](sat_vec1.npz), [part 2](sat_vec2.npz). The [first enclosure](sat_curve.py) takes the better of adjacent trial lines and an upper chord, giving [maximum width .000434185 or less](sat_width.csv). The tighter [polynomial check](sat_uniform.py) interpolates **vectors** at seven adjacent knots, after choosing signs by overlap. Multiply degree-six Lagrange polynomials by 6! to keep integer coefficients. On interval i the variable is s = 64t − i. The output stores coefficients in increasing powers of s for L as numerator over denominator.

The code uses R′ = 64R. With n,d scaled by 64, K = 10¹⁴, D′ = Kd and H′ = d−Kn, the last test becomes positivity of 64Kd³ − ‖D′(64X+64tY)v + H′(64Z)v‖². It checks this, d, and the cleared gap above the line by converting each polynomial to the Bernstein basis. Every [minimum scaled coefficient](sat_uniform.csv) is positive. Since Bernstein basis functions are nonnegative and sum to one, these 192 tests cover every point of the 64 closed intervals. The coefficient calculations use Python integers. The sparse integer actions check magnitude bounds before products.

The saturation set H−FI ≥ 0 is convex, so the threshold function is convex. At the simple zero in block 6 the derivative in U is positive. A zero derivative would force Dv = 0 and give a zero for all U, contradicting strict positivity above the enclosure. The simple root thus depends analytically on t. Equality on any straight segment would force affinity throughout, ruled out by the midpoint. At t = 0 the normalized first trial has expectation of Y below −4. At the exact root its expectation of R is at most 60 × 10⁻¹⁴ since Z = 20D ≤ 60I. The weight off the ground vector is bounded by this number using the unit gap. The operator norm of Y is at most 28 by the absolute row sum of at most 24 diagonal hops plus 4. Therefore the Y expectation on the ground vector differs by at most 56√(60 × 10⁻¹⁴) and stays negative. Implicit differentiation gives positive slope at zero, hence strict increase throughout.

## Reproduce

Use the sibling [shell-sector directory](../hubbard-shell-sectors/) and this directory from the same revision. Use Python with NumPy and SciPy, assertions enabled, and a compiler supporting OpenMP and signed 128-bit integers. Run in a scratch copy. The checks regenerate CSV outputs. The optional generation flags can change vector bytes and are unnecessary for checking the stored certificates.

```bash
sha256sum -c sat-archive.sha256
g++ -O3 -std=c++17 -fopenmp -shared -fPIC integer_gram.cpp -o integer_gram.so
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2
python saturation.py
python sat_interval.py
python sat_right.py
python sat_curve.py --pin
python sat_refine.py
python sat_curve.py
python sat_uniform.py
python sat_inverse.py
python sat_audit.py
```

The 69 Gram tests regenerate proposed factors and check them in integer arithmetic. Margins may vary. [The full-space audit](sat_audit.py) checks orthogonality, invariance, spin, all five trial vectors, the three triangle inequalities, all knot actions and all 64 midpoint identities. For new proposals use `sat_refine.py --generate` and `sat_curve.py --generate` in a separate copy. [Numerical scouting](sat_screen.csv) and [gap estimates](sat_gap.log) only guided the choices. This is a finite-matrix calculation and makes no thermodynamic claim.
