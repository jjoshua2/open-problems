# Closed-shell hyperangular variance certificate: N6 balanced planar quantum dot

The exact finite continuum lower bound **1100 total Ha** improves the prior
spin-dependent Hall–Post certificate 1093.657838667 by exactly
6.342161333 Ha. It is not a ground-state energy prediction or an accepted
leaderboard score. The projected CCSD value 1119.79 is context, not a
certified upper bound. No claim of literature-best after the bounded search.

Official QMBL source `instances/QDot2D/harmonic_6_O_3_3_w100.json` at
8f93cdc52874c5da118c520485f6ce9b5d2eda16, Git blob
0fbd021258afdc873e9f9d4df87c49328f60b9d6, is preserved verbatim with
QMBL license. H = sum_i [-Δ_i/2 + ω²|r_i|²/2] + sum_{i<j} 1/r_ij
in strict plane, no field, fixed 3↑3↓. Waltersson, Wesslén & Lindroth,
Phys. Rev. B 87 035112 (2013), DOI 10.1103/PhysRevB.87.035112,
arXiv:1004.4081, journal Table II / equations 20,25 are source convention.
Use ω=99.9999999999 below both official 100 and printed meV ratio
1185.720/11.85720=100; confinement monotonicity extends bound. Registry
prior exact row preserved with source link. Method is a new generalization
of previous certified N3 hyperangular work and separate N6 Hall–Post proof;
no duplicated pair proof.

## 1. Exact closed-shell angular sector

Make an orthogonal center-of-mass + relative Jacobi coordinate transformation
in particle index for each Cartesian direction. COM contributes exactly ω.
Relative D=10 internal dimensions use two 2D Jacobi vectors u,v in the first
spin group, a,b in the second, and c proportional to the difference of the
group centers. Hyperradius ρ²=|u|²+|v|²+|a|²+|b|²+|c|².
Relative kinetic in polar coordinates decomposes into one radial operator and
angular Laplacian on S^9. The harmonic degree l is an exact angular kinetic
label with eigenvalue l(l+8), not assumed a conserved label for interacting H.

In noninteracting oscillator, each group of 3 must occupy distinct lowest
orbitals 1,x,y times Gaussian. This closed shell is unique. Two groups give
total energy 10ω. Minimum polynomial degree of an antisymmetric relative
angular harmonic is thus l≥4: otherwise its product with oscillator radial
Gaussian and COM ground would be below the antisymmetric oscillator floor.
At l=4 uniqueness follows likewise from unique oscillator ground. Its
degree-four harmonic polynomial is proportional to
P=(u_x v_y−u_y v_x)(a_x b_y−a_y b_x), with independent group Jacobi vectors;
it is translation invariant and harmonic. Normalize its angular probability
as P² times uniform S^9. Simultaneous inversion commutes with Coulomb.
Even sector has l=4 unique projector P0 and other l≥6; gap
6(6+8)−4(4+8)=36, yielding G=18/ρ in angular operator after multiplying
energy by ρ. Odd sector l≥5 has centrifugal excess
[5(5+8)−4(4+8)]/(2ρ²)=17/(2ρ²) and needs no moment correction.

## 2. Exact angular marginal beta distributions

For any pair x_ij=|r_i−r_j|²/(2ρ²) in [0,1]; sum over all 15 pairs x_ij=3
exactly (centered total squared pair distances=6ρ²). Under uniform
Gaussian relative coordinates with variance1 per scalar, weighted by P²,
homogeneity gives independence of direction and radius², with radius²
distributed chi-square D+2l=18. Angular moments are therefore uniquely
determined from Gaussian moments divided by radial moments. Use spin
permutation symmetry within groups.

Same-spin pair r_i−r_j=√2 u (choose Jacobi basis), x=|u|²/ρ².
Integrating independent v gives E[(u×v)²|u]=|u|², so weighted |u|²/2
is gamma shape2; dividing its moments by those of radius²/2 shape9 yields
Beta(2,7) angular distribution.

Opposite-spin pair can choose each group's Jacobi basis so electron offset
from group center is √(2/3)u or √(2/3)a. If group center difference is
√(2/3)c then r_i−r_j=√(2/3)(u−a+c)=√2 t, t=(u−a+c)/√3.
Integrate independent v,b: weight reduces to |u|²|a|². Conditional on t,
the two 2D Gaussian vectors u,a have means ±t/√3, each component variance
2/3, cross covariance +1/3 times identity. If z=|t|², Wick formula gives
E[|u|²|a|²|t] = (z/3+4/3)^2 + 4/9 − 4z/9
= z²/9+4z/9+20/9. Unconditional norm E|u|²|a|²=4.
Thus distribution of |t|²/2 is gamma mixture shapes3,2,1, with weights
2/9,2/9,5/9 respectively (normal Gaussian radial moments E z=2,E z²=8).
By independent radius²/2 shape9, angular x=|t|²/ρ² has corresponding
Beta(3,6), Beta(2,7), Beta(1,8) mixture. Moment identity holds all powers,
which determines probability on compact [0,1]. This is exact, no simulation.
There are 6 same-spin and 9 opposite-spin pairs. Variance calculation does
not assume pair independence.

## 3. Polynomial Coulomb floor and variance reduction

For y=1−x in [0,1], exact positive binomial series gives
1/sqrt(2x) ≥ f(x) = q Σ(k=0..80) binom(2k,k) y^k/4^k,
with rational q=7071067811865475/10^16 <1/√2 (verified square).
At collision true potential diverges; polynomial finite is still lower.
f is nonnegative convex, all pair x sum3. Jensen A=15 f(1/5)
is a global lower, W=Σ f−A≥0 and W≤a=15 f(0)−A.
In l4 angular state's exact beta distributions compute p=E W>0.

**New covariance device:** subtract common slope*x, slope b=−569/100,
from each f. Since sum x=3, total variance is unchanged while individual
pair variances shrink strongly. Unlike naive independence, use triangle
inequality in L2 for centered random variables:
Var(W) ≤ (6 sqrt Var_same(f−b x)+9 sqrt Var_cross(f−b x))² = c_upper.
Every beta moment E y^k=(9−a)_k/(9)_k rational, and square roots
outward using exact integer-square-root upper. Thus p,c_upper,a exact,
not statistical estimates. Coarse raw Cauchy was too weak; linear
subtraction is material in high density (screen archives).
Exact values approximately A=23.7170824, p=7.7959644,
c_upper=122.6668593, a=83.8312366.

## 4. Angular Schur and radial Barta

Even sector operator beyond base l4 angular kinetic and A/ρ is bounded by
(G Q0 + W)/ρ, Q0=1−P0, G=18/ρ. Rank-one P0 W P0=pP0,
cross norm²=Var W≤c_upper. Q0 block ≥G. For G>p,
t1=p−c_upper/(G−p) is a lower by Schur complement:
p−t1≥0,G−t1>0 and product ≥c_upper. Universal t0=pG/(G+a+p):
sqrt(p)||P0ψ|| ≤ ||sqrt(W)ψ||+sqrt(a)||Q0ψ||, then Cauchy
weighted by G gives p||P0ψ||²≤(1+a/G)E[operator]; also
p||Q0ψ||²≤(p/G)E[operator]. Adding yields t0. Both rigorous for
each ρ, no assumption of angular-radial separability. Odd sector uses
17/(2ρ²) alone; t0/ρ ≤17/(2ρ²) because 18p≤(17/2)(a+p), checked.

Remove base l4 centrifugal by writing radial amplitude ρ^4 g(ρ), measure
ρ^17 dρ. Choose positive g=exp(−ωρ²/2+integral b_radial) with continuous
piecewise cubic Hermite logarithmic correction b_radial on 128
exact rational intervals and constant tail. Total local energy including
COM: 10ω−(b'+b²)/2+ωρb+[A−17b/2+t(ρ)]/ρ.
At origin b(0)=2(A+p)/17 removes the singular term for even t1 (and
odd has extra positive centrifugal). For each even interval multiply
difference from target by positive ρ and positive denominator of t1
(or t0), remove first-cell exact zero factor, prove all Bernstein
coefficients nonnegative (subdivision implemented but depth0 suffices).
For odd multiply by positive ρ², include 17/2, same exact check.
Tail constant B>0, use t0 both parities; derivative of t0/ρ no worse
than −2p/ρ². Therefore ω B R²≥max(A−17B/2,0)+2p makes local energy
nondecreasing beyond R; exact value at R≥target. All 128 even t1 and
128 odd cells, tail passed. Positive ground-state transform for radial
compact core then closed quadratic form gives rigorous lower. b continuous,
so g,g' continuous at interfaces, no spurious delta terms. No eigenvalue
approximation or variational state normalization enters the checker.

Run `python certify.py` in this directory, standard library only;
recomputes moments, validates pinned official metadata and prior, exact
polynomial cell/tail replay. Proposal code uses SciPy only to find witness
and is not trusted. Failed and alternative numerical screens retained
separately as unverified proposals. Exact proof target 1100, not the
numerical screen 1100.1064.
