# The spin-2 interval widens throughout the hopping range

**Finite-cell corollary, 26 December 2026.** Take the same periodic 4×3 six-electron Hamiltonian as in the [two-curve proof](FIRST_CURVE.md). Set x = 20p + 7 where p is the diagonal hopping, so x runs from 0 to 1. Use U₁ for the 0 → 2 crossing, U₂ for 2 → 3. All derivatives here are with respect to **x**.

| Quantity | Strict lower bound | Strict upper bound |
|---|---:|---:|
| U₁′ | 1.48 | 2.03 |
| U₁″ | .37 | .74 |
| U₂′ | 3.77 | 7.91 |
| (U₂ − U₁)′ | 1.74 | 6.43 |

Thus **both boundaries are strictly convex** and the spin-2 interval grows strictly, from approximately 2.99347 to 6.70916 in U. Increasing p by .01 anywhere in the range increases the width by more than .348. The result does not assume a fitted slope between knots.

[Exact checks](spin_width.py) · [320 positive polynomial tests](spin_width.csv) · [Bounds and endpoint checks](spin_width.log). Run `python spin_width.py` after the [first](FIRST_CURVE.md) and [saturation](SATURATION.md) checks on their archived inputs. All pass/fail decisions use integer or rational arithmetic. The log also prints decimal summaries.

## From a value guarantee to a curvature guarantee

A small uniform error in values alone does not control derivatives. Here a uniform spectral gap gives an analytic neighborhood that lets us bound the derivatives too.

1. **Gap at a true crossing.** In each relevant block use the same trial and floor C as in [the first proof](FIRST_CURVE.md). At both bracket ends C − μ > .048, by four new signs per interval. Affinity extends this to the root. The older bound on the variance is 10⁻¹⁰, so the off-ground norm is below 10⁻⁵/.048. A fifth sign proves the difference in the two trial double occupancies exceeds .091. Using ‖D‖ ≤ 3, the true difference g = ∂ᵤ(E₀−E₆) exceeds .091 − 12 × 10⁻⁵/.048 = .0885.
2. **A parallel curve.** Fix x within any closed polynomial interval. Let P be its degree-12 guide. Set u(z) = U₁(x) + P(x+z) − P(x). Define f(z) as the difference of the two simple block eigenvalues along (x+z,u(z)), with f(0) = 0. For real z staying in that interval, u(z) differs from the true crossing by at most 2 × 10⁻¹⁵. Both block minima increase with slopes between 0 and 3 in U, so |f| ≤ 6 × 10⁻¹⁵ there.
3. **Complex disk.** On |z| ≤ R = .003, the guide coefficient sums give |P′(x+z)| < 2.1. In each block the matrix perturbation norm is at most B |z| with B = 24/20 + 3 × 2.1 = 7.5. This is at most .0225, below half the gap. On a circle of energy radius .024 about the unperturbed block minimum the resolvent of the Hermitian center has norm ≤ 1/.024. The perturbation times that resolvent has norm below one, so the circle stays in the resolvent set. Its spectral projection retains rank one. The enclosed eigenvalue is analytic and within B |z| of its original value by the same resolvent argument. Therefore |f| ≤ 2BR on the disk.
4. **One-sided differentiation.** One of the two real directions from x stays in the interval for length h = R/8. On that segment the degree-16 Taylor polynomial for f has error at most 2BR (h/R)¹⁷/(1−h/R) by the Cauchy coefficient bound. Its absolute value is therefore below 6 × 10⁻¹⁵ plus that tail. The code constructs rational weights for the first and second derivatives at zero from 17 points on [0,h]. It verifies the identities on every monomial through degree 16. Reflecting the segment only changes the sign of the first derivative. Multiplying the absolute weight sums by the value bound gives |f′(0)| < 8.224 × 10⁻⁹ and |f″(0)| < .003728. These derivatives of the polynomial equal those of f at zero.
5. **Recover the actual curve.** By implicit differentiation |P′−U₁′| ≤ |f′(0)|/g = ε, bounded above by 9.30 × 10⁻⁸. For a simple minimum the second derivative along a linear matrix perturbation V is −2 times the quadratic form of the inverse of H−E on the orthogonal complement, evaluated on the projected vector Vψ. This follows by differentiating the eigenvector equation once in the orthogonal gauge. Its inverse norm is ≤ 1/.048. Replacing the guide tangent by the true one changes V by at most 3ε. In the **difference of two blocks**, the two quadratic terms change in total by at most 4(2B·3ε + 9ε²)/.048. Hence

       |P″ − U₁″| ≤ ( |f″(0)| + 4(2B·3ε + 9ε²)/.048 ) / g < .047.

   On the real interval the coefficient sums give 1.485 < P′ < 2.028 and .427 < P″ < .675. This proves the first two rows of the table, including at the knots by the implicit branch.

## Bounding the other slope

Write R₆ = 20(H−F) in block 6, where F is the saturated energy. At the upper transition the minimum is zero, the next eigenvalue exceeds one, and ⟨∂ᵤR₆⟩ is strictly positive. The [saturation proof](SATURATION.md) already establishes convexity. Thus endpoint derivative bounds suffice.

At each endpoint the archived trial gives the lower enclosure, checked again by exact equality. Its expectation of R₆ at the true root is at most 60 × 10⁻¹⁴. Its off-ground norm is at most the square root of that number. For s = 3.77 on the left or 7.91 on the right, evaluate ∂ₓR₆ + s ∂ᵤR₆. Its norm is bounded by 28 + 60s. The trial means are about −.004209 and +.001598. The code checks that the expectation errors, at most twice the norm bound times the off-ground norm, cannot reverse either sign. Since U₂′ = −⟨∂ₓR₆⟩/⟨∂ᵤR₆⟩, this gives the third row. Subtract the bounds for U₁′ to obtain the final row.
