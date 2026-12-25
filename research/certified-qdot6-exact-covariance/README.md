# Exact pair-pair covariance closes more of the six-electron dot gap

Two strictly improved total-Hartree continuum lower floors from exact
closed-shell angular pair covariance, not sampling:

| Fixed 3↑3↓ QDot2D | Previous verified lower | New certified lower |
|---|---:|---:|
| ω=4 | 57.806974098 | 58.75 |
| ω=100 | 1100 | 1112.9 |

The original Hall–Post floor for ω100 was 1093.657838667, now improved by
19.242161333 total Ha across the two hyperangular certificates. No claim of
exact ground state or accepted leaderboard score. Source raw JSONs at QMBL
pin 8f93cdc52874c5da118c520485f6ce9b5d2eda16, exact Git blobs in
source_manifest.json; actual source projected CCSD values 62.2496131249
and 1119.79 are not certified upper bounds. Use conservative ω less than
official and printed physical frequency ratios as in base proof.
Original registry rows and exact source links saved.

The base closed-shell radial and parity argument is retained from
`BASE_THEOREM.md` (previous separate registered proof). New development:
replace triangle inequality on pair variances by exact joint covariance.
At K80, variance falls from previous safe 122.6668592 to exact **5.0783524**.
This enables longer positive Coulomb polynomial: K40 for ω4, K320 for ω100.
All coefficients including exact variance and local energy witnesses
are verified with stdlib-only rational arithmetic.

## 1. Closed-shell Gaussian representation

As derived in base proof, relative dim10, unique minimum l=4 angular
harmonic P=(u×v)(a×b). Equivalently P is proportional to product of
the two oriented area determinants formed by original particle differences
(0−1,0−2),(3−4,3−5), each a 2D vector pair. Spin permutations and
interchanging whole spin groups preserve P². Let relative Gaussian
coordinate vectors for each Cartesian direction have covariance I/2
on the 5D mean-zero particle subspace. Weighted by P², radius² has
Gamma(shape9,scale1) independent of angle, by homogeneity.
Pair e=(i,j), normalized particle vector a=(e_i−e_j)/√2, and
x_e=|a·(X,Y)|²/ρ², y_e=1−x_e. The complement quadratic form
Y_e=ρ² y_e corresponds to Q_e=I−aaᵀ (on relative subspace).
Same-spin/opposite-spin one-pair beta moments from base proof retained,
with exact marginal tests against each bivariate generating series.

For distinct pairs e,f define normalized bivariate moment generating
G(s,t)=E[P² exp(sY_e+tY_f)]/E[P²] in unweighted relative Gaussian.
Let b be normalized f vector, c=a·b, γ=1−c², u=1−s−t, D=u+γst.
Tilted inverse covariance is proportional to
M=I−sQ_e−tQ_f=u I+saaᵀ+tbbᵀ.
Rank-two determinant is det(M)=u³ D since relative dimension5.
Two Cartesian independent Gaussian integrals contribute det(M)^−1
and covariance M^-1/2. The inverse rank-two identity is
uD M^-1 = D I − s(u+t)aaᵀ − t(u+s)bbᵀ + st c(abᵀ+baᵀ).
All dot products of particle difference vectors in rank terms use
denominator 2 and c∈{0,±1/2}; exact rational. Common 1/2 covariance
factors cancel in normalized P².

Expand each area square into three terms with coefficients 1,−2,1;
nine products, each has fourth-order Gaussian X and fourth-order Y
moment. Wick formula E[X_i X_j X_k X_l] =
C_ij C_kl + C_ik C_jl + C_il C_jk. Thus weighted expectation is
degree four in covariance entries, denominator (uD)^4 and normalized
rational polynomial numerator J(s,t), J(0,0)=1. Overall
G(s,t)=J(s,t)/(u^7 D^5).
Exact generating.py (symbolic discovery) and independent standard
library rebuild_generating.py reconstruct all numerator polynomials.
Class enumeration under all 72 spin-preserving/exchanging permutations
partitions 105 unordered distinct edge pairs into six classes
with multiplicities 6,36,18,9,18,18. No assumption of independent edges.

## 2. Exact coefficient and moment evaluation

Let H=(u^7 D^5)^−1. Scale variables by4, so U=1−4s−4t,
D'=U+16γst integer polynomial, and scaled H coefficients are integers
(the product expansions (1−4s−4t)^−7 and (1−4s−4t+16γst)^−5
both integral formal power series). Recurrence
U D' ∂_t H = −(7 U_t D'+5 D'_t U) H.
Initialize t^0 coefficients binom(11+i,i)4^i from (1−4s)^−12.
For j≥1, coefficient s^i t^(j−1) determines j H_ij from
strictly prior j, or smaller i in same j. Verify exact integer division
and symmetry, then multiply numerator scaled by4, common denominator L.
This avoids unstable subtraction of large approximate moments.
Independent alternative denominator formula is the finite expansion
D^-5 = u^-5 Σ_k (−1)^k binom(k+4,k) γ^k s^k t^k u^-k,
so coefficient H_ij unscaled equals
Σ_{k≤min(i,j)} (−1)^k binom(k+4,k)γ^k
 (11+i+j−k)! / [(11+k)!(i−k)!(j−k)!].
Independent auditor compared representative K80 coefficients and all
six class low moments by original-coordinate polynomial Gaussian integrals.

If G_ij denotes unscaled coefficient, E[y_e^i y_f^j] =
G_ij i!j! / (9)_(i+j), since Gamma9 radial variable independent.
Coulomb polynomial f(x)=q Σ_{k=0..K} binom(2k,k)(1−x)^k/4^k,
q rational lower for 1/√2 as before. Pair product E[f_e f_f] is
computed exactly from coefficient table. Aggregate by total degree n:
scaled G_ij numerator / (4^(i+j)L) and f coefficients /4^(i+j)
gives common denominator 16^n L (9)_n, use exact integer sum.
Univariate terms computed from exact beta moments, all distinct pair
products from the six classes. Exact variance of sum = E[(Σ f)^2]−
E[Σ f]^2; no Cauchy cap, no statistical samples, no independence.
For K40, p≈6.29245433 and var≈2.25560925.
For K320, p≈9.60156129 and var≈16.19077750.

## 3. Transfer to rigorous local radial lower

Base proof supplies pointwise sum x=3 and convexity Jensen
A=15 f(1/5), W=Σ f−A≥0, a=15f(0)−A upper, p=E W.
Rank-one even minimum angular sector and spectral gap G=18/ρ give
t1=p−var/(G−p) (G>p) and always t0=pG/(G+a+p).
Odd sector excess17/(2ρ²), t0≤17/(2ρ) checked.
The exact variance above makes t1 significantly stronger. Both parity
sectors use common positive radial Barta function for l=4 baseline,
continuous piecewise cubic b=∂log g+ωρ, with cusp exact at origin,
constant positive tail. Local energy and exact Bernstein checks as in
base proof, full proof covers every radius and full fixed-spin sector
without angular-radial separability assumption.
ω4: 64 even t1 and 64 odd cells, no subdivision, tail 75.4157.
ω100: 128 even t1 and 128 odd cells, no subdivision, tail1278.1493.
The numerical radial screen 58.7980 and1112.9724 is not used by checker;
declared lower floors 58.75 and1112.9. Failed 64-cell high density proposal
retained. Other frequencies and larger-shell feasibility negatives retained
separately. No external dependency beyond Python stdlib for main replay.

Run `python certify.py` from packet root, recomputes generating numerators,
class counts, exact covariance for selected K, verifies actual source
hash and frequency, exact radial cells and tail. Proposal SciPy and
discovery SymPy untrusted; independently checked theorem and coefficient
recurrence, independent audit separate package. `SHA256SUMS` protects
immutable packet.
