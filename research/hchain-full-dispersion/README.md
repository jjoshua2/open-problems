# Uncut dipoles and quadrupoles on finite neutral hydrogen chains

The [compact response](../hchain-spin-support/README.md) gave up too much energy at 10 bohr. Keep the entire hydrogenic tail, compute direct interactions through the overlapping region, and bound the expense of exchange between like spins. This change alone improves all ten finite comparisons. Adding mixed dipole–quadrupole terms improves them further. For H10 at 10 bohr the latter step gains over 10.42 µHa in the upper bound.

## Scope and comparisons

For an open all-electron continuum chain of N fixed protons separated by R bohr, set D = −N/2 − E₀ including nuclear repulsion. The table gives **lower bounds on D in µHa for the whole chain** truncated downward. Exact outward-rounded energies are in [bounds.csv](bounds.csv). This is a deterministic research result for separation into neutral H atoms at fixed nuclear coordinates. It does not establish stability against other fragments, an equilibrium length, statistical superiority over stochastic estimates, a leaderboard measurement or an exact energy.

| R | N | Previous | Uncut dipoles | Dipoles and quadrupoles |
|---:|---:|---:|---:|---:|
| 10 | 2 | 6.038198 | 6.504831 | 7.659107 |
| 10 | 4 | 19.495510 | 19.732585 | 23.204666 |
| 10 | 6 | 32.626980 | 32.959594 | 38.749565 |
| 10 | 8 | 40.090760 | 46.162369 | 54.270099 |
| 10 | 10 | 51.565480 | 59.326732 | 69.752088 |
| 15 | 2 | 0.563962 | 0.568707 | 0.614854 |
| 15 | 4 | 1.710729 | 1.724969 | 1.863780 |
| 15 | 6 | 2.858593 | 2.882336 | 3.113818 |
| 15 | 8 | 4.006519 | 4.039767 | 4.363920 |
| 15 | 10 | 5.154453 | 5.197205 | 5.614028 |

The references are the [H2 proof](../certified-h2-dissociation-two-sided/README.md) and [H4 through H10 prior CI](../certified-hchain-disjoint-cusp-r10/BINDING_DEPENDENCIES.md) at R=10 and the [spin-support bounds](../hchain-spin-support/bounds.csv) at R=15. [Instance inputs](../certified-hchain-retained-localization-kinetic/inputs.json) pin the ten geometries, spin populations and continuum basis. The compact proof remains useful for its arbitrary-length results. The new estimates here are only for N = 2, 4, 6, 8 and 10.

## State and direct matrix

Use atomic units and orient the chain along positive z. Assign one electron coordinate per center, with alternating spins. With local radius r and φ = exp(−r)/√π, take the product of φ at all sites times

$$
P=1+\sum_{i<j}\left[-\frac{A}{d^3}p_i^T D_1 p_j
+\frac{B}{d^4}(p_i^T D_2 q_j-q_i^T D_2 p_j)\right],
\qquad d=(j-i)R.
$$

Here p = (x,y,z)(1+r/4), q = (xz,yz,z²−(x²+y²)/2), D₁ = diag(1,1,−2), D₂ = diag(1,1,−1), A = 41/100 and B = 8/5. The dipole control omits B in P and keeps the same conservative exchange budget. Antisymmetrize independently within each spin. The state has N/2 electrons per spin with no total-spin projection.

First compute the numerator of H+N/2 and the norm before antisymmetrizing. Split the Hamiltonian into assigned atomic terms and neutral pair interactions W. The functions 1,p,q times φ are mutually orthogonal, and the shifted atomic form is diagonal in that basis. Acting on φf and dividing by φ gives

$$
Lf=-\tfrac12\Delta f+\partial_r f,\quad L1=0,\quad
Lp=\widehat{x}(1+r)/2,\quad Lq=2q/r.
$$

Here the hatted vector is the unit radial vector. All functions have square integrable weak second derivatives. The radial moment in φ² is (k+2)!/2^(k+1). Squared norms are 1, three times 87/32, then 3/2, 3/2, 9/2. Corresponding shifted atomic entries are 0, three times 19/16, then 1, 1, 3. [transfer.py](transfer.py) sums every configuration pair with at most two mismatched orbitals. Each W must cover every mismatch. All other spectator sites contribute overlaps. This includes single-mismatch and diagonal terms.

The coefficients come from rounding the leading isolated-pair optima. For each transverse pp term, the coupling after removing d⁻³ is (13/8)² and the cost is 2(87/32)(19/16), giving A near 0.409. For transverse pq, the coupling after removing d⁻⁴ is −117/16 and cost 87/32 + (3/2)(19/16), giving B = 1.625. The longitudinal scaling follows from the same ratios with its own angular factors. Only the explicit rounded state enters the proof.

### Direct Coulomb through the tails

Each W pairs transition charges ρᵢⱼ = ⟨i|j⟩δ₀ − φ² fᵢ fⱼ. In Fourier space write w = ik and K = (1+|k|²/4)⁻¹. The transform with positive exponential of exp(−κr)/π is 8κ/(κ²+|k|²)² by spherical integration. Applying (−∂κ) to orders 0,1,2 and setting κ=2 gives K², −K²/2+2K³, −3K³+6K⁴. Generate Cartesian powers by differentiating in w using ∂ₐKⁿ = n wₐ Kⁿ⁺¹/2.

The separation vector in W is dẑ + xⱼ − xᵢ. Use −w for the left charge and w for the right. Each resulting monomial multiplies 4πKⁿ/|k|², so its w powers are spatial derivatives. The radial inverse transform is 1/r minus the sum over j=1…n of Yⱼ, the inverse transforms of 4πκ^(2j−2)/(|k|²+κ²)ʲ at κ=2, by geometric summation. Starting from Y₁ = exp(−κr)/r,

$$
Y_{j+1}=\left(1-\frac1j\right)Y_j-\frac{\kappa}{2j}\partial_\kappa Y_j.
$$

At positive axial separation, odd transverse derivatives vanish. Taylor expansion in x²+y² gives

$$
\partial_x^{2a}\partial_y^{2b} F(r)\big|_{\rm axis}
=\frac{(2a)!(2b)!}{2^{a+b}a!b!}(r^{-1}\partial_r)^{a+b} F(r).
$$

Apply remaining z derivatives as ordinary derivatives in d. The identities also hold distributionally, and all evaluations are at d>0. This gives an exact rational Laurent polynomial plus exp(−2d) times another. In particular the 1s–1s interaction is exp(−2d)(1/d+5/8−3d/4−d²/6). All tails are retained.

## Absolute exchange bound

Let h = r+r²/4. Then |p| = h and |q| ≤ r². Define

$$
F(r)=1+\left(\frac{5A}{2R^3}+\frac{20B}{9R^4}\right)h^2
 +\frac{5B}{9R^4}r^4.
$$

The absolute pair contribution to P is at most

$$
C_{ij}=\frac A{d^3}(h_i^2+h_j^2)+
\frac B{d^4}\left(h_i^2+h_j^2+\tfrac14(r_i^4+r_j^4)\right).
$$

Use 2ab ≤ a²+b² and hᵢrⱼ² ≤ hᵢ²+rⱼ⁴/4. The integral test after the second term gives ζ(3) ≤ 5/4 and ζ(4) ≤ 10/9. Thus |P| ≤ 1+Σ Cᵢⱼ ≤ ∏ F(rᵢ).

For the shifted atomic action, use |Lp| ≤ 1+h and |Lq| ≤ 2r. The dipole contribution for one pair is bounded by 2A[1+3(hᵢ²+hⱼ²)/2]/d³. The mixed contribution is bounded by B[1+3(hᵢ²+hⱼ²)+3(rᵢ⁴+rⱼ⁴)/4]/d⁴. For the latter, bound rᵢ²+rⱼ² by 1+(rᵢ⁴+rⱼ⁴)/2, the two h r² products as above, and 4hᵢhⱼ by 2(hᵢ²+hⱼ²). This gives 3Cᵢⱼ plus (2A/d³+B/d⁴). The sum of the constants is at most one for these ten chains, so |Σ Lᵢ P| ≤ 3∏ F(rᵢ).

### One-site kernel and permutation sum

For two assignments differing in the center of a coordinate by distance b, the pointwise absolute overlap envelope is exp(−r−r′) F(r) F(r′)/π. Denote a mass upper by M(b) and a density upper by U(b)/π. For b=0 take M(0) = ⟨F²⟩ and U(0)=1 since F's coefficients are bounded term by term by the exponential series. Otherwise b is a positive multiple of 2R. Set t=r+r′, s=r−r′. Integration around the center axis gives the exact mass

$$
\frac1b\int_b^\infty e^{-t}\int_{-b}^b
 r r' F(r) F(r')\,ds\,dt,\qquad r=(t+s)/2,\quad r'=(t-s)/2 .
$$

[exchange.py](exchange.py) integrates the inner polynomial exactly. The outer powers integrate to exp(−b) times Tⱼ with T₀=1, Tⱼ=bʲ+jTⱼ₋₁. Take U(b) = exp(−b) F(b)² with exponential rounded upward. Indeed exp(−t) F(t)² decreases for t≥b≥20 by degree ≤8 and nonnegative coefficients. The Coulomb potential anywhere is at most U(b)/2+2M(b) by splitting at radius 1/2. Put C = max over b of (U(b)/2+2M(b))/M(b), using the same rounded masses throughout.

Antisymmetrization is an orthogonal projection commuting with H. After cancellation of the common factorial, only one signed sum of permutations is needed in each matrix element. The identity gives the direct terms. By absolute values the sum of the other norm terms is bounded by

$$
X=\left(\operatorname{per}\!\left[M(2R|i-j|)\right]_{i,j=1}^{N/2}\right)^2-M(0)^N.
$$

The two spin blocks have identical matrices. The subtraction removes exactly the identity product of rounded masses. For a permuted matrix element let H act on the unpermuted trial. Its atomic contribution costs at most three times the overlap envelope. The three electronic Coulomb terms in each W cost at most C each by integrating one coordinate first. Proton repulsion is at most 1/R. Thus the nonidentity numerator costs at most

$$
Y=X\left[3+\binom N2(3C+1/R)\right].
$$

With direct shifted numerator upper V and exact direct squared norm Z, [prove.py](prove.py) checks Z>X and V+Y<0 before using

$$
E_0 \le -N/2+(V+Y)/(Z+X).
$$

The negative numerator requires the upper denominator. All exponentials are powers of exp(−2R), enclosed by reciprocating the positive exponential sum to degree 120 with and without one additional copy of its last term. The omitted tail is smaller than that term because all subsequent ratios are below 1/4. All other operations use integers and exact rationals. The exchange numerator budget is rounded up independently in the CSV.

## Reproduction

Use Python 3.10+ with only the standard library. Run in this directory with assertions enabled.

```sh
python3 prove.py > replay.csv
diff -u bounds.csv replay.csv
python3 test_transfer.py ../certified-hchain-retained-localization-kinetic/inputs.json
python3 audit.py bounds.csv
```

The tests check atomic entries, transition-charge normalization, the direct neutral 1s formula, dipole and mixed far-field coefficients including orientation, exchange limits, archived source hashes and the exact ten-row replay. Omitting the inputs argument skips the source check.

[Independent replay](AUDIT.md) derives the direct kernels by axial residues, integrates the exchange envelopes in different coordinates and checks every displayed bound without importing the primary implementation.

## Growing chains

[Two-term binding estimate](asymptotic/ASYMPTOTIC.md) uses the isolated-pair response in disjoint blocks to keep a remainder uniform in chain length. This is a large-spacing result. The ten finite comparisons above use only the explicit trial at the specified spacing.
