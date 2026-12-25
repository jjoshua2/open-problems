# Independent audit: QMBL square transverse-field Ising TDL

**PASS for both directed bounds.** For the QMBL instance at the exact
registered input field (h=152219/50000), with Pauli normalization and
unit ferromagnetic bond coupling, the independently verified thermodynamic
per-site enclosure is **[−3.25604491, −3.22205744]**.

The archive has SHA-256 `8f72edc80dbac6d9022e14bd26c06ee869b28b515661f8541decd6272ceff374`.
Its internal manifest matches every other member. Archive `official.json`
has the matching pinned and current upstream Git blob
`6f0f8a5aefd1d48ae2565491f455cd3354c4127a`.
[QMBL pinned entry](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/blob/8f93cdc52874c5da118c520485f6ce9b5d2eda16/tdl/TFIsing/square_inf_3.04438.json).
Rader–Läuchli [Eq. 15 and Table B.1](https://arxiv.org/pdf/1803.08566)
confirm the Hamiltonian convention and comparison points. The paper quotes a
critical-field estimate of 3.04438(2). The proof uses the exact **benchmark**
parameter 3.04438; it is not a proof that this decimal is the exact phase
transition.

## Lower certificate

Reconstruct the weighted integer operator A on a 4×4 patch. Group each Pauli
support by its oriented translated shape, subtracting its minimum x and y.
Summed by these groups, the only surviving coefficients are −12q on each of
the horizontal and vertical nearest-neighbor bond classes, and −12qh on the
single X-site class. This independently verifies the cancellation without
assuming that checking only one torus excludes aliasing. Translating A over
any sufficiently large torus gives 12q times its physical H.

Lift the witness to a vector (v>0) on all 65,536 product-basis states and
check every exact integer row of (65536 A v\ge C v). All off-diagonal
entries of A are nonpositive. The congruence
(B=\operatorname{diag}(v)(A-C I/65536)\operatorname{diag}(v))
has row sums (r_i\ge0) and off-diagonals (B_{ij}\le0). Thus
(z^T B z=\sum_i r_i z_i^2+\sum_{i<j}(-B_{ij})(z_i-z_j)^2\ge0).
Translate and add these PSD inequalities, then divide by (12qN). Exact
lower = `-256065790471/78643200000` (≈ −3.25604490243276).
The floating-point eigensolver was only a witness generator.

## Upper certificate

Normalize the positive quantum torus amplitudes
(psi(s)\propto\prod_{\langle ij\rangle}w(s_i,s_j)) with equal/unequal
weights (p=6,q=5). Squaring gives bond weights (p^2,q^2), proportional
to (e^{K s_i s_j}) with (K=\log(p/q)\ge0), not (2K).
Each of the (2N) bonds and each site is symmetry equivalent, so the trial
density is (-2\langle ZZ\rangle-h\langle X\rangle).

By [GKS](https://doi.org/10.1063/1.1664600), covariance of spin monomials is
nonnegative with nonnegative finite couplings and site fields. Deleting
every bond outside the 11×11 interior therefore gives a **lower** bound on
the central-bond correlation.

For (X_i), remove the four incident classical bonds. In the off-diagonal
numerator, the equal/unequal pair multiplies to (pq) on each such edge,
hence (langle X_i\rangle=(pq)^4Z_{\rm hole}/Z_{\rm full}) where the
unconstrained center spin is present in both sums. The ratio is
(1/\mathbb E_{\rm hole}[\cosh(K S)]) with (S) the four-neighbor spin
sum. Expanding (cosh(KS)) gives exactly the even monomials, all with
nonnegative coefficients. Adding positive fields to a complete exterior
nearest-neighbor ring therefore **raises** the denominator by GKS on the
hole model. At finite volume send those fields to +infinity; this is
conditioning on a positive-probability all-plus ring, factors from outside
the ring cancel, and what remains is exactly the finite hole patch with
plus bonds at its boundary (two at each corner). Taking the reciprocal then
gives a lower bound on (X_i), not on the energy. Since (h>0), both lower
correlation bounds give the required **upper** Rayleigh-energy bound.

A new independent 11×11 integer row transfer inserts the central **vertical**
bond in its inter-row kernel (the archive code inserts a horizontal bond
within one row), with parameter pair (6,5). The transfer was checked by
full 3×3 enumeration under free/plus and full/hole choices. Results exactly
match the frozen rationals and imply (ZZ\ge0.19290257718ldots),
(X\ge0.93163543631ldots), and (e\le-3.2220574439664436ldots).
Internal sums, signs and divisions are exact; conservative reported decimals
were checked as rational comparisons. The archive finite-depth replay also
gave −3.2034997355739145, but is weaker and is not needed for the enclosure.

## Thermodynamic limit and comparison

For fixed m, tile large open squares of side L by m×m open squares. The
omitted coupling norm per site for seams is at most (2/m+O(m/L)), and
the leftover strip contributes only (O(m/L)) to the density for the
bounded finite-range Hamiltonian. Thus limsup and liminf of the open-square
density differ by at most (4/m) for every m, giving a limit. Changing to
periodic boundaries shifts the density by at most (2/L).
Both inequalities hold on every sufficiently large torus before taking
that limit. No finite-size extrapolation is used.

The independent proof width is about **0.03398746**. The best listed
numerical variational iPEPS point (D=3) is −3.234260711; the rigorous upper
is **0.01220327** higher, about 0.3773% of its magnitude. The extrapolated
−3.2342623 is neither a bound nor beaten. Close does not mean certified
accurate to that gap, as the true energy is only known to lie in the proof
interval. No claim of a leaderboard score improvement, literature-best
rigorous bound, or phase conclusion is supported by this audit.

## Replay

`python qmbl_tfising_tdl_independent_replay.py qmbl_tfising_tdl_critical.tar.gz`

The replay uses only Python standard libraries and never executes the
archive's Python code. Separately, all six supplied certificate replay
commands completed from these same archive bytes; no test was run on the
user's workstation. No public writes.

