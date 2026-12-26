# Test plan

Frozen before the first numerical runs. This is a local experiment tied to research-index at 5cb314bb45378fcdd15167c1c5ba1659658428b5. There are no claims to upstream rows.

* Controls use the balanced Hubbard model. Compare the exact ground vector at U=2 with the same vector multiplied by a finite, positive, optimized Gutzwiller weight at target U. Keep signs, zeros and the target Hamiltonian fixed. Test the marginal contribution of the switched exponential over two Lanczos steps with and without this change. Track raw energy, residual fraction and signs separately. Include an inexpensive determinant optimized at the target.
* Try grouping hopping paths by change in double occupancy. At one and two hops, compare the best variational linear combination to ordinary Lanczos and to splitting only kinetic and potential, including both product orders. Compare against deeper ordinary Lanczos as a nonnested control. Also test full resolution by endpoint double occupancy. Count a useful two-hop result if it removes at least 20% of the remaining median error of the separate kinetic/potential words on held-out cells with the determinant parent. The harder test is beating four Lanczos steps on a majority.
* Use two-leg ladders as development graphs. Keep all 3- and 4-row graphs away from feature selection. Vary U, filling and boundary. When selecting a small set of directions or fitting energy errors, use quantities from the development set only. Distinguish a fixed recipe with coefficients solved in the target Ritz problem from direct prediction of an unseen energy. Retain bad overlaps, degeneracies and negative transfers.
* Cross-check against known cluster energies and independent matrix constructions. No sampled scorer or reference-derived trial can establish an entry.

## Added after the first 23 training graphs

Training misses often have a partially filled degenerate kinetic shell. On all such cases, use every pair of up and down free determinants at that energy, without requiring the two choices to coincide. Keep the original optimized Slater Gutzwiller parameter in the full spanning calculation so comparisons are nested and the kinetic tie-break cannot remove any basis direction. Compare shell K2, shell split2 and shell path2 to single-parent K4 and K6. Compare within the shell against K4 as well. Preserve the original single-parent test unchanged.

## Before inspecting any test energies

Fit coefficients and choices live in fit.json. The selected columns by training order are -+, 0-, --, +0 (rightmost acts first). Compare fixed log error regressions, using variance per site and a shell flag as the simple primary diagnostic, with constant, variance-only, gap size, and extra features. Report both log and absolute errors. For a lower cost control also test a single contracted reference selected in the shell before applying a single copy of the two-hop basis. A tie in the reference energy may leave this strategy ambiguous. Keep all test rows.
