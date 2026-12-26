# Both ground-spin transitions across a hopping interval

**Computer-assisted result for one finite Hamiltonian, 26 December 2026.** Take the 4×3 periodic square lattice, six electrons, nearest hopping 1, diagonal hopping p on both diagonals and repulsion U ≥ 0. For **every −7/20 ≤ p ≤ −3/10** the ground multiplet follows the same sequence.

| U | Ground spins |
|---|---|
| Below U₁(p) | 0 |
| U₁(p) | 0 and 2 |
| Between U₁(p) and U₂(p) | 2 |
| U₂(p) | 2 and 3 |
| Above U₂(p) | 3 |

Each entry occurs once per listed spin. **Both thresholds increase strictly with p.** The new [first curve](first_functions.csv) has a certified enclosure of width 2 × 10⁻¹⁵ in U. The earlier [saturation curve](SATURATION.md) has width 10⁻¹⁴. In particular **U = 6 gives spin 2 everywhere**. At U = 4 the change from 2 to 0 is strictly between p = −0.321309689323892 and −0.321309689323891. See [five inverse bounds](first_inverse.csv).

| p | U₁, rounded for display | Ground spin at U = 8 |
|---|---:|---:|
| −.35 | 3.070823612824 | 3 |
| −1/3 | 3.590959183284 | 3 |
| −.325 | 3.871219069756 | 2 |
| −.30 | 4.805787550839 | 2 |

The example came from a [miss in an error forecast](GAP.md). A closed-shell trial can converge inside the wrong symmetry sector over a whole region of parameters. A small variance within that sector cannot certify global optimality. This is a reason to test rival sectors separately. Neither boundary predicts the spin of the large, differently filled stripe cells.

**Follow-up.** [Derivative bounds](SPIN_WIDTH.md) prove strict convexity of the first curve and quantify how fast the interval between the two curves widens.

![Ground spin versus diagonal hopping and repulsion on the six-electron torus](spin_diagram.svg)

[Regenerate the figure](spin_diagram.py) with `python -S spin_diagram.py`. It joins the enclosure midpoints at 257 equally spaced hopping values. Use the bounds below to resolve near-boundary points.

## Query the bounds

Run from this directory using Python's standard library. Pass decimals or fractions as strings. [first_phase.py](first_phase.py) deliberately returns an unresolved label inside the narrow enclosures.

```bash
python first_phase.py -1/3 4
python first_uniform.py -0.35 -1/3 -0.325 -0.30
python sat_uniform.py -0.35 -1/3 -0.325 -0.30
```

## What has to be excluded

Write x = 20p + 7 in [0,1]. Use the [balanced basis and spin witnesses](CROSSINGS.md) and the [endpoint exclusions](SATURATION.md). Total energies below use the same normalization. The 48,400 configurations split into 16 invariant blocks. A floor with a pin means the bound holds on the subspace orthogonal to one fixed vector of known spin. The min–max principle permits at most one eigenvalue below the floor in that block. If present, it is simple there and has the pin's spin by commutation with total spin squared. The same pins work throughout the interval. Blocks 0, 6 and 7 carry the spin 0, 2 and 3 witnesses respectively. At a saturated endpoint the spin-3 vector has the exact energy F = (x−57)/5.

These are the endpoint lemmas used below. Each floor holds in the whole balanced space with only the listed directions removed. Non-strict inequalities suffice. Sources are the [left lower-U tests](sat_interval.csv), [left saturation tests](sat_gram.csv), [right U = 3 tests](integer_margins.csv), [right intermediate tests](interval_positive.csv) and [right high-U tests](sat_right.csv). The free floors follow from the gap above the closed shell at each endpoint.

| x | U | Common floor | Pin blocks |
|---:|---:|---:|---|
| 0 | 0 | −12.9 | 0 |
| 1 | 0 | −13.2 | 0 |
| 0 | 2 | −12 | 0 |
| 1 | 3 | −12 | 0 |
| 0 | 7/2 | −11.55 | 0, 6 |
| 1 | 5 | −11.5 | 0, 6 |
| 1 | 4 | −11.75 | 0 |
| 0 | 4 | −11.52 | 6 |
| 0 | 6 | −11.4 | 6 |
| 1 | 7 | −11.3 | 6 |
| 1 | 9 | −11.2 | 6 |

At (1,4) use the unpinned test for block 6 and interpolation from U = 3 to 5 elsewhere. At (0,4) block 0 has an unpinned floor −11.5. Interpolate from 7/2 to 6 in the other blocks. At (0,6) and (1,9) the spin-3 direction attains the floor, so it needs no exemption.

Set l = 2 + x, L = 2 + 2x, P = (7 + 3x)/2 and H = 4 + 3x. By affinity, the floor at L is −12 + x/4 except for pin 0. At H it is −11.52 + .22x except for pin 6. Throughout l ≤ U ≤ P a common floor except for pins 0 and 6 is

    C = −12 + (23 − 3x)(U − l)/80.

To see this, interpolate the two lower and the two upper corners first. At a fixed x, the available rise from l to P is .45 + .05x. The rise used by C is smaller by 3(1−x)²/160. In particular the second eigenvalues of both blocks are bounded below by C.

## A single crossing inside the strip

For each x let A and B be the polynomial guide minus and plus 10⁻¹⁵. The [integer checker](first_uniform.py) proves L < A < B < P and supplies a nonzero trial in each block. Fix x. Each trial vector stays fixed as U moves. Write μ for its mean energy, V for its variance and E for the block minimum. Since the second eigenvalue is at least C, the Temple inequality gives

    μ − V/(C − μ) ≤ E ≤ μ   when μ < C.

At both A and B the checker proves C − μ > .01 and V < 10⁻¹⁰ in both blocks. At A the upper bound for block 0 is strictly below the lower bound for 6. At B the reverse holds. The gap estimate persists between them by affinity and the variance estimate by convexity of the squared norm of the residual. Thus only the two simple block minima can win there.

The trial weight outside the block ground vector is at most V/(C−μ)² < 10⁻⁶. The trial and true expectations of an observable O then differ by at most .002 ‖O‖, from the trace norm of the difference of their rank-one projectors. The trial expectations of the double occupancy D in 0 and 6 are respectively above .21 and below .18. Since ‖D‖ ≤ 3, the derivative of E₀ − E₆ with respect to U exceeds .018 throughout the bracket. There is exactly one zero.

The hopping derivative with respect to x has norm at most 24/20 by the absolute row sum. The block-6 trial expectation exceeds the block-0 trial expectation by more than .1. The difference for the ground vectors therefore exceeds .0952. The two simple block eigenvalues are locally analytic. Hellmann–Feynman and implicit differentiation give dU₁/dx > 0. The polynomials agree at knots, and uniqueness identifies the same analytic crossing on adjacent intervals.

## No other ground-state changes

Each segment or polygon uses a common exclusion subspace and affine Hamiltonian. A fixed trial strictly below the floor at all vertices stays below the interpolated floor inside. [Thirteen exact margins](first_outer.csv) cover the outer polygons.

1. From 0 to l use the early singlet trial at (0,0), (1,0), (0,2), (1,3). From l to L use the left trial at (0,2), (1,3), (1,4).
2. For each fixed x, the block-0 trial used at A also lies below the one-pin floor at L. At A it lies below both C and the minimum of block 6. The smaller of those two is a floor except for pin 0 at A. Interpolate to exclude every competitor on [L,A]. The symmetric argument for the block-6 trial from B to H uses the one-pin floor at H.
3. The [integer trial at six](sat_six.csv) wins on both triangles with vertices (0,4), (0,6), (1,7) and (0,6), (1,7), (1,9). Together they cover H through 6 + 3x. The smallest margin is above .00482.
4. From 6 + 3x on, the [uniform saturation certificate](SATURATION.md) gives exactly one change, from 2 to 3. Its lower bound is strictly above that line.

## Reproduce and audit

In a scratch copy, first check the input lemmas following [CROSSINGS](CROSSINGS.md) and [SATURATION](SATURATION.md), including their spin and invariance checks. Keep the sibling hubbard-shell-sectors folder. With assertions enabled, NumPy and SciPy installed, run

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
sha256sum -c first-archive.sha256
python first_outer.py
python first_uniform.py
python first_inverse.py
python first_audit.py
python -S first_phase.py
```

[Vector generation](first_nodes.py) and `first_outer.py --generate` are optional proposals. The first early trial at U = 1.5 missed the (1,3) inequality by about .0018. Moving its anchor to 1.8 resolved the miss. Direct interpolation of the floating root estimates failed the first interval at a radius of 10⁻¹² even after raising the degree from 9 to 11. At each node the final checker instead intersects the two exact affine trial quotients and rounds to 10⁻²¹. This moved some guides by about 4 × 10⁻¹³. The floating [guide list](first_guide.txt) is diagnostic only.

On each of 64 intervals the code interpolates 13 adjacent nodes for the guide and each trial vector. It clears the Lagrange denominators, forms Gram products of the trial and its three Hamiltonian images, and checks strict positivity of the required polynomials via their Bernstein coefficients. Sparse integer actions use row sums below 2¹⁶ and coordinates below 2⁴⁶ in magnitude. Subsequent contractions use Python integers. [The certificate table](first_cert.csv) records bit lengths of positive minimum scaled coefficients. Recompute to verify all [1,216 signs](first_uniform.log). At radius 10⁻¹⁶ the first interval failed this sufficient test.

[The separate audit](first_audit.py) acts on the full 48,400 rows at each vector knot and checks every compression by lifting it back. Direct rational interpolation and moment calculations reproduce [258 strict orderings](first_audit.log) at the knots and interval midpoints, with smallest separation above 8.58 × 10⁻¹⁷. This samples the implementation independently of the polynomial sign checker. The uniform guarantee comes from the sign checks and the endpoint lemmas.
