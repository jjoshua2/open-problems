# Wigner local angular quartic descent — exact improved anisotropy and adaptive quadratic lemma

Source-only analytic follow-up to AGGREGATE-ANISOTROPY.md/aggregate note aad11b72c3c218d5d574139f69453774bf1594ec50f9d4f9f0550f77d7abd367, RIGIDITY Git3d213c83..., FORCE e0ee9e7c..., independent arbitrary-subset tail lemma e7597fe8... and finite obstruction 3a6a64f81c4297e542c2abd3ec63a3f9148d8b232c99c00e187c79d07ab88b9b. No catalogue target/record/physical state evaluation. Same density-one periodic continuum Hamiltonian, classical comparison w_A, D≥0, own images/self unchanged. This is distinct from sharpening denominator derivative or tuning cutoffs: improve the *symmetric negative-curvature estimate itself* using the exact fourth angular Legendre polynomial and local curvature compatibility, with an optional adaptive per-tag move.

## 1. Exact pair angular improvement

For a given pair separation r with unit radial vector u, represent displacement vectors b_i,b_j as complex z,w in the plane with real axis u. Write x=(e_i·u)^2, y=(e_j·u)^2 for normalized move directions (arbitrary if zero move), A=|b_i|², B=|b_j|²; A,B in this subsection are displacement squares, not the inverse-cube traces below. Independent symmetric signs give Δ=±b_i∓b_j. The even fourth term of the Coulomb expansion is r^-5 H4(Δ), where

H4(z)=|z|^4 P4(Re z/|z|) = [9|z|^4+20|z|² Re(z²)+35 Re(z⁴)]/64.

This follows by expanding P4(cosθ)=(35cos⁴θ−30cos²θ+3)/8. Self terms obey H4(b_i)≤A²(3/8+5x/8), since x²≤x. For complex directions θ,φ the independently signed mixed term divided by AB (if both nonzero) is

[36+18 cos(2θ−2φ)+60(cos2θ+cos2φ)+210 cos(2θ+2φ)]/64.

Indeed use E|Δ|⁴ self plus AB(2+4cos²(θ−φ)); mixed |Δ|²Re Δ² = 3AB(cos2θ+cos2φ); mixed Re Δ⁴ =6AB cos(2θ+2φ). Bound both cosine terms with coefficients18,210 by1, use cos2θ=2x−1, obtaining mixed ≤ AB[9/4+15(x+y)/8].

Let g(x)=3(1+x)/2. For x,y∈[0,1], 2√(g(x)g(y))≥9/4+15(x+y)/8. Square the equivalent √[(1+x)(1+y)]≥3/4+5(x+y)/8; the difference is separately concave in x and y, so its minimum is at a corner. Corner values 7/16,7/64,7/64,0, all nonnegative. Young/AM-GM then bounds mixed by A²g(x)+B²g(y). Consequently

E H4(Δ) ≤ |b_i|⁴(15/8+17x/8)+|b_j|⁴(15/8+17y/8).

This improves the raw bound E|Δ|⁴≤4(|b_i|⁴+|b_j|⁴) once summed along negative-curvature directions. Signs of odd terms canceled exactly; no approximation of P4.

## 2. Sum using local negative-curvature compatibility

Return to A_i=Σ_{j≠i,images}r^-3, P_i=Σ2uu^T/r³, M_i=(3/2)P_i−A_i I. Let m_i=(-λmin M_i)_+≤A_i (since λmax(P_i)≤2A_i); for nonzero move choose corresponding negative-curvature unit e_i, and Q_i=max(H0,A_i). Then Σ r^-3 x_i=(A_i−m_i)/3≤A_i/3 directly from e_i^T M_i e_i=-m_i. Set b_i=R_i Q_i^-1/3 e_i, R_i≤Rmax<1/2; no move if m_i=0. Every incident separation has |b_i|≤R_i r. The displacement guard |Δ|≤2Rmax r prevents collisions on each ray to the moved configuration, no assumption of prior packing.

The fourth term summed over unordered pairs and images is at most

Σ_i |b_i|⁴ Σ_{j,images} r^-5(15/8+17x_i/8)
≤ Σ_i |b_i|⁴ Q_i^(2/3) A_i(15/8+17/24)
= (31/12) Σ_i A_i Q_i^-2/3 R_i⁴.

Use pointwise r^-2≤Q_i^(2/3), positive coefficients and the exact weighted x_i sum just proved. The higher even tail beyond n=4 is bounded by geometric series using |P_n|≤1 and |Δ|²/r²≤4Rmax²:

E tail ≤ [4Rmax²/(1−4Rmax²)] E|Δ|⁴/r⁵
≤ [16Rmax²/(1−4Rmax²)] (|b_i|⁴+|b_j|⁴)/r⁵.

Summing and using r^-2≤Q_i^(2/3) again gives additional coefficient 16Rmax²/(1−4Rmax²). All second and higher differences converge absolutely over period images by the existing force/Hessian proof; standard fixed background/self conventions and own-image displacements cancel as in parent. Average second order is exactly −1/2 Σ_i m_i R_i² Q_i^-2/3 by independent signs. Every displaced configuration is classically bounded below by w_A, so pointwise

D ≥ overline[Q_i^-2/3 (m_i R_i²/2−C(Rmax) A_i R_i⁴)],
C(Rmax)=31/12+16Rmax²/(1−4Rmax²).

This is the improved local compatibility lemma. It uses only the weighted trace of the negative eigenvector to improve the fourth term, and not regular-neighborhood or close-tag counts.

## 3. Fixed amplitude and adaptive squared defect
Fix R_p=Rmax and move only when m_i>ρ_new A_i, ρ_new=2C(R_p)R_p². Then

D≥(R_p²/2) overline[Q_i^-2/3(m_i−ρ_new A_i)_+],
overline[Q_i^-2/3(λmax(P_i)−ζ_new A_i)_+]≤4D/(3R_p²),
ζ_new=(4+2ρ_new)/3.

Exact comparison ρ_new=8R_p²/(1−4R_p²)−17R_p²/6, strictly smaller than the earlier crude symmetric bound for every nonzero R_p. Thus for the same anisotropy threshold, larger amplitudes are permitted, lowering the anisotropy penalty coefficient. No derivative change.

Alternatively choose Rmax²=1/15 so C=533/132, and adapt per-tag R_i²=m_i/(4C A_i) for A_i>0,m_i>0, otherwise0. Since m_i≤A_i, R_i²≤33/533<1/15. Substitution maximizes local quadratic in R_i² and proves

D ≥ (1/(16C)) overline[Q_i^-2/3 m_i²/A_i].

Interpret zero A_i term as0. Write e0=(λmax(P_i)−4A_i/3)_+, m_i=(3/2)e0. The exact weighted quadratic excess bound is

overline[Q_i^-2/3 e0²/A_i] ≤ (64C/9) D = (8528/297) D.

This avoids a fixed excess threshold above4/3 and avoids chosen global R_p^-2; the price is a squared defect instead of linear. It is reusable independently of the finite coefficient formula and holds pointwise, hence for expectations. A directly weighted conversion for q=max((4/3)H0,λmax(P)) follows from parent algebra with ζ0=4/3: loss from ideal clipping ≤ overline(e0 A_i/(ζ0² Q_i²)). By Cauchy, express the product as (Q_i^-2/3 e0²/A_i)^(1/2) × A_i^(3/2) Q_i^-5/3. Second factor ≤H0^-1/6 because A_i≤Q_i. Therefore

overline(A_i/q_i) ≥ overline(min(A_i,H0))/(ζ0 H0) − sqrt[(8528/297)D/(ζ0^4 H0^(1/3))].

For any fixed slack t>0 Young changes the last loss into t + [8528/(1188 ζ0^4 H0^(1/3) t)]D. No R_p^-2 term, explicit weighted bound; not claiming finite improvement.

## 4. Does this rescue the previous finite coefficient target? No within either simple formula

The earlier exact universal obstruction gives necessary B<2 for any c_cert≥.35997 at r_s≤75 (T<9, κ'≤1/4, ζ≥4/3, exact optimal 2×2 quadratic conversion). Also ζ<8/5 and H0<11 are necessary. With improved ζ_new, ρ_new<2/5 implies R_p² < (2/5)/(31/6)=12/155, since ρ_new≥(31/6)R_p². Yet the same anisotropy conversion coefficient satisfies

B ≥ 4/(3R_p² ζ_new² H0^(1/3)) > 4/[3(12/155)(8/5)²(5/2)] = 775/288 > 2,

contradiction even with all other terms optimistically absent. This is stronger than a failed numerical parameter choice; the refined quartic constant is real progress but insufficient for that finite formula.

For the adaptive square bound, if linearized by Young with slack t, ideal c0 with no penalty is at most sqrt(.152)<.4. Baseline u0≤3/4; replacing by u0−t multiplies ideal coefficient by 1−t/u0. To certify c*>.359 forces t/u0<1−.359/.4, hence t<2/25. With H0<11 and ζ0=4/3, the resulting coefficient B_a,Young=(8528/297)/(4ζ0^4 H0^(1/3)t) > 28/[4(4/3)^4(5/2)(2/25)] > 2, the same contradiction. Keeping the square-root term instead of Young does not establish the needed coefficient with the existing worst-case conversion either: set hypothetical δ*=c*√π/√r_s, Dbar=δ*/2 and K/(2ℓ)=δ*/2. If ideal c0≥c*, the kinetic term is (c*/c0)u0, at least .359/.4 of u0, leaving a gap <.08 (u0≤.75). Yet H0<11 and square-root coefficient C'≥sqrt[(8528/297)/(ζ0^4 H0^(1/3))]>sqrt(28/(4×2.5))>1.6; δ*>.359/5>.07, so C'√(δ*/2)>.288, more than enough to satisfy the inequality already at δ*. By continuity, the sufficient inequality also permits a strictly smaller δ. This does not describe an actual physical state; it only shows this worst-case inequality cannot exclude the required threshold.

Conclusion: this is a genuine improved angular quartic estimate and threshold-free adaptive squared excess. But neither simple conversion beats the prior finite obstruction. A next distinct route must prove directly weighted angular closeness stronger than mere local negative curvature (e.g. constraints linking neighbor shells or multi-site correlated displacements). The algebraic local curvature condition alone allows ζ0=4/3 and an anisotropic positive-semidefinite Hessian; no near-isotropy follows solely from it. No finite target, record, phase, or long-range crystallization claim. Independent proof review required.
