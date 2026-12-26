# Fixed-spacing neutral binding from alternating spin supports

At **15 bohr**, an explicit trial proves that H8 and H10 lie below eight and ten separate neutral H atoms by at least **4.006519398** and **5.154453030 µHa total**, respectively. It improves the shorter archived trials too. At **10 bohr** the same construction proves binding but loses all five comparisons. These are upper bounds on the fixed-nucleus ground energy in the specified spin population. They do not compare with molecular fragments or establish equilibrium stability.

## What changed

The [disjoint-ball trial](../certified-hchain-retained-localization-kinetic/AUDIT.md) eliminates every interatomic term but gives up about 91.49 µHa per atom in cutoff energy at R=15. The [all-pair response](../certified-hchain-cluster-response/README.md) addresses growing separation. Here only *like spins* need mutually disjoint interiors. Alternating spins lets the radial base extend to R, while just the dipole orbitals stop at R/2. Overlap of two base clouds is harmless because their screened contribution has the favorable sign. This separates the expensive cutoff from the small response. The base penalty at R=15 drops below 0.000079 µHa per atom.

## Finite comparisons

Let D = −N/2 − E₀, measured here in **µHa for the entire chain**. Each new number below is a lower bound on D, rounded down. The comparison column uses [prior inputs and source blobs](../certified-hchain-retained-localization-kinetic/inputs.json), [H2 at R10](../certified-h2-dissociation-two-sided/README.md), the [R10 dependency audit](../certified-hchain-disjoint-cusp-r10/BINDING_DEPENDENCIES.md) and [H8](../certified-hchain-dispersion8-r15/README.md) and [H10](../certified-hchain-dispersion10-r15/README.md) dispersion CI. In particular [issue 62](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/62#issuecomment-8067304841) already reports strict binding for H10. The earlier disjoint-ball baselines in the finite-upper index are weaker than the archived CI results.

| N | R=15 prior | R=15 here | R=10 prior | R=10 here |
|---:|---:|---:|---:|---:|
| 2 | 0.526696717 | 0.563962074 | 6.038198794 | 3.759976338 |
| 4 | 1.232130 | 1.710729501 | 19.495510 | 12.937488030 |
| 6 | 2.101370 | 2.858593069 | 32.626980 | 22.125228256 |
| 8 | 2.970590 | 4.006519398 | 40.090760 | 31.313365009 |
| 10 | 0.801650 | 5.154453030 | 51.565480 | 40.501373601 |

The trials give no lower bound on E₀. For example, combining the H2 R15 result with the [earlier floor](../certified-h2-dipole-point/README.md) only puts D in [0.563962074, 41.501515] µHa. No stochastic comparison, leaderboard score or exact eigenvalue is inferred.

## Wavefunction

Atomic units throughout. Open chain of N protons at spacing R along z, one electron per site in the product before antisymmetrization, alternating spin labels. Use the continuum all-electron Hamiltonian including nuclear repulsion. This is a trial in the sector with N/2 electrons of each spin. No total-spin or spatial symmetry projection is assumed.

Write φ = exp(−r)/√π, and ⟨·⟩ for integration against 4r² exp(−2r) dr. Define

- g = [1 − (r/R)ᴮ]₊ with B = 2R−3, G = ⟨g²⟩, s = φg/√G.
- f = (1+r/4)[1 − (2r/R)ᵏ]₊, with k = 8 at R=10 and 9 at R=15.
- pₐ = φ xₐ f for a in x,y,z, in coordinates relative to the site. These orbitals are deliberately unnormalized.

Take the product of all s orbitals. Add for each i<j the same product with sites i,j replaced by

$$
-\lambda d_{ij}^{-3}\sum_a D_a p_a(i)p_a(j),\qquad
D=(1,1,-2),\quad \lambda=41/100,\quad d_{ij}=R|i-j|.
$$

Antisymmetrize independently within each spin. Like-spin centers are at least 2R apart. Different assignments have disjoint interiors, with zero boundary trace and almost-everywhere disjoint gradients. Thus all exchange integrals and cross kinetic forms between permutations vanish. Antisymmetrization leaves the quotient unchanged. Opposite-spin overlap is allowed. These compact continuous piecewise smooth orbitals belong to the form domain.

## Exact reduction and the one-sided step

Set

$$
\epsilon=\langle (g')^2\rangle/(2G),\quad
m=\langle r^2 f^2\rangle/3,\quad
u=\langle r^2 gf\rangle/(3\sqrt G),\quad
v=\langle r^4 f^2\rangle/15,\quad
t=\langle 3f^2+2rff'+r^2(f')^2\rangle/6.
$$

The hydrogen ground-state transform gives the form of h+1/2 on φF as half the integral of |∇F|² against φ², by integration by parts with the zero trace. Thus s costs ε, each p has norm squared m and shifted form t. Parity and angular orthogonality kill the single-site cross terms.

For each pair of centers split out the neutral interaction W, comprising proton repulsion, two cross attractions and electron repulsion. Its matrix elements are Coulomb pairings of local transition charges ρ_ab = ⟨a|b⟩δ₀ − a b. The following cases exhaust the expansion because W acts on two sites and the unacted sites must overlap.

1. A local s-to-s charge has potential zero outside radius R and nonnegative inside by the spherical shell theorem. The other nucleus is at distance at least R, so the electronic average contributes at most zero. This applies to the base and to diagonal spectator terms. On a pair with a spectator base, the unchanged excited partner forces the same Cartesian index by orthogonality. Dropping these nonpositive terms gives an **upper** bound.
2. Each s-to-p transition is a pure dipole −u along its axis. Its support is at most R/2. The interaction between axes a,b is δ_ab Dₐ u²/d³. The two base–response orders give −12λu²/d⁶. Two distinct responses sharing one excited site contribute with trace ΣDₐ³ = −6, spectator overlap m and six ordered choices per triple.
3. Each neutral pₐ-to-p_b charge has only a quadrupole outside its ball. Its second moment is −v(δ_ab δ_cd + δ_ac δ_bd + δ_ad δ_bc) in indices c,d. Contraction with harmonic derivatives removes the trace. The two Taylor factors 1/2 cancel the two factors of 2. The response self-interaction before its weight is
   v² (∂xx + ∂yy − 2∂zz)²(1/d) = 9v² ∂zzzz(1/d) = 216v²/d⁵ on the axis.
   These multipole calculations are exact since the only angular harmonics are of degrees 0, 1 and 2 and the monopoles vanish. Tangency follows by continuity from larger separations for bounded compact densities, with point charges at distinct centers.

Sum over distinct unordered pairs and triples,

$$
S_k = \sum_{i<j}d_{ij}^{-k}, \qquad
T = \sum_{i<j<k}(d_{ij} d_{ik} d_{jk})^{-3}.
$$

The squared norm is Z = 1 + 6λ²m² S₆. Subtract the base shift on the two replaced sites to get

$$
E_0+N/2 \le N\epsilon+
\frac{12\lambda[\lambda m(t-m\epsilon)-u^2]S_6
+216\lambda^2v^2S_{11}-36\lambda^2 m u^2 T}{Z}.
$$

## Every even length, including arbitrarily large chains

Take products of normalized even blocks before antisymmetrization, continuing the alternating pattern. The one-site marginal in a block has an s part plus a sum of |pₐ⟩⟨pₐ| weighted by κᵢ Dₐ², where κᵢ = λ²m Σⱼ≠ᵢ dᵢⱼ⁻⁶/Z within that block. Tracing out the other excitation removes s-p coherence. All interblock terms involving s are nonpositive as above. The remaining pair term is 216 v² κᵢ κⱼ / d⁵, using (∂xx + ∂yy + 4∂zz)² in place of the signed contraction.

The integral test gives ζ(6) ≤ 6/5 and ζ(5) ≤ 5/4. Therefore κᵢ ≤ 12λ²m/(5R⁶) and the total interblock cost per atom is at most

$$
270 v^2 R^{-5}\left(12\lambda^2 m/(5R^6)\right)^2 < 30\times10^{-15}\ {\rm Ha}.
$$

Blocks of ten and an optional 2, 4, 6 or 8 remainder prove **D/N ≥ 1.879 and 0.2819 µHa** respectively at R=10 and 15 for every positive even N. Taking blocks of 440 and 1,250 respectively, and tiling any remainder as above, proves **liminf D/N ≥ 4.56982 and 0.573048 µHa** along even lengths at those fixed spacings. The remainder has bounded size. These claims require neither existence of a thermodynamic limit nor extrapolating a finite-chain value.

## Reproduction and audit

Run in this directory with Node.js 18+ and no packages.

```sh
node bound.js > replay.csv
diff -u bounds.csv replay.csv
node audit.js
```

[Rows](bounds.csv) use integer femtohartree (10⁻¹⁵ Ha). The first two shift endpoints enclose the **computed upper expression**, never the true energy. Only the last column is a total energy upper. The last length at each R is an auxiliary block.

[Primary](bound.js) uses directed integer intervals at 80 decimal places and an integration-by-parts recurrence. For x=2L and moment of (r/L)ʲ truncated at L, M₀ = 1 − (1+x+x²/2)e⁻ˣ and Mⱼ = (j+2)Mⱼ₋₁/x − x²e⁻ˣ/2. The exponential tail past degree 220 is bounded by the last included term since x≤30. [Independent audit](audit.js) uses 55 places, positive Poisson tails and a separate assembly of the unshifted numerator. Two Codex agents derived the contractions independently and checked all twelve evaluations. This is computational review, without human peer review. The ten live instance Git blobs matched the archived source hashes in the linked inputs on 26 December 2026.
