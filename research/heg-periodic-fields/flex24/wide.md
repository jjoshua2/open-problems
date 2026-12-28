# Wider radial and angular moments

Exploratory after seeing the Full and R-panel energies. Keep the Flex trial and its translation projection, twists, and polarized spin sector. Refit on the same A0–2/A3–4 split as before. The original A5–8 energies are already known. Use them to screen, then verify the final fit with fresh draws.

Let H be the [centered local harmonic fields](angular.md), with the conjugate corresponding to a negative angular index. At each center construct real parts of products of one to four fields with total index zero. Use each unordered monomial once, identifying the overall conjugate. The maximal angular index is 6 and p runs from 0 to 2.

* Density uses only zero angular indices, through degree four. It is a nonlinear *local* density control. Its products do not reduce to a pair potential.
* Triad adds every degree-two and degree-three angular invariant. This allows radial curvature p = 2 in all three positions. Include the fourth-degree density terms here too so both increments measure additional angular information.
* Wide adds fourth-degree angular products with total radial order at most one. These include alignments between modes that cannot be written as products of local powers.

Fit the same normalized damping .03 with a **separate** metric, two forces and cross-signal shrinkage. Use the full step when supported by the cross prediction, a .23 bound on the metric-job standard deviation, and the same .9 tanh cap as Full. No selection by twist. The preselected candidate is Wide. Report Density, Triad, Wide and the paired increments over Full and Triad. A resolved new gain needs both held-out halves and independent chains beyond three chain and block errors. A negative incremental result remains in the record.

## Derivatives

At a center store both H and its conjugates as U, with U₀ = 1. Pad lower-order products with ones. For four factor slots, including repeats, the trace is

    Re[ Σ_i (ΔU_i) ∏_{a≠i} U_a + 2 Σ_{i<j} G_ij ∏_{a≠i,j} U_a ],
    G_ij = Σ_x (∂_x U_i)(∂_x U_j).

There is **no** implicit conjugation in this Gram matrix. The slots already encode every conjugation. Summing each neighbor derivative and the squared central derivative once per center avoids looping over neighbors for every monomial. The gradient accumulates the complex product of the three other slots. Conjugate that product when contracting against an unconjugated input with the real dot product. Compare to the older direct cubic kernel on all shared features. Also test four-factor derivatives by signed finite differences.
