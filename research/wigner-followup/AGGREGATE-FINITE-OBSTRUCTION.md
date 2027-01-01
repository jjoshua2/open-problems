# Wigner aggregate linear-tail finite coefficient diagnostic — rigorous obstruction within this sufficient formula

Independent analytic follow-up, no catalogue/target evaluation. Parent aggregate prospective exact aad11b72c3c218d5d574139f69453774bf1594ec50f9d4f9f0550f77d7abd367, rehashed; public AGGREGATE-ANISOTROPY.md commit6d0f9d2b9f15447cd2724f1ffe90b9d6a156f266. Arbitrary-subset tail lemma e7597fe8252827fd576a6261dff27322764f35c7ecac742576389924814da123, independent PASS267233b21d524007f545f222ed2c867de69895f9ffff54adeead759949793944, and exact earlier source RIGIDITY3d213c83..., FORCE e0ee9e7c..., fixed source diagnostic e5baffde.... Use only the already supplied range r_s≤75 and necessary coefficient c_*=.35997, not any individual catalogue cell or target numerical state.

## 1. Linear-defect aggregate finite inequality

Use exactly original notation: ρ=8R_p²/(1−4R_p²), ζ=(4+2ρ)/3, H'=ζH0, q_i=max(H',λmax(P_i)), Q=max(H0,A), 0<R_p<1/2. Symmetric negative-curvature bound from aggregate source: overline[Q^(-2/3)(λmax(P)−ζ A)_+]≤4D/(3R_p²). Its existing algebra implies

overline(A/q) ≥ overline(min(A,H0))/H' − [4/(3R_p² ζ² H0^(1/3))]D.

Choose fixed lower slack η_l>0, v=max(0,min(H0,T−S−η_l)) and upper threshold H1>T with H0>H1, so H'>ζH1. Let K_l be the exact lower trace-tail constant from our lemma, K_u the upper constant for A>H1 (choose any fixed η_u>0 with H1≥T−S+η_u). Then previous independent review gives K_a=4 max(H0,H1)^(2/3)/[3R_p²(H'−ζH1)] and active fraction ≤(K_u+K_a)D. Set u=v/H', κ'=τ−τ²[1+14η_f/(1−η_f)^4]>0, η_f=2τR_f<1 as in original aggregate formula. The pointwise lower clipping and weighted active derivative control yield

u ≤ B Dbar + 2√(Dbar K/(κ'H')),
B = u K_l + B_a + B_z + B_d,
B_a=4/(3R_p² ζ² H0^(1/3)),
B_z=(5/2)/(κ'R_f² H'^(1/3)),
B_d=dconst √[(K_u+K_a)/(κ'H'^(1/3))].

Use original dconst14, or independently checked tighter diagonal derivative dconst=√13/2^(1/3) from earlier root diagnostic; obstruction below ignores B_d completely, so applies to either. All terms nonnegative. This preserves full kinetic, no additional Pauli term. These are the same original aggregate field and Taylor bounds, with the two earlier sqrt(Dbar) penalties replaced by linear ones at fixed slack.

For ℓ=√π r_s, δ=Dbar+K/(2ℓ), exact optimal 2×2 quadratic form gives δ≥u/λ, λ=(B+√(B²+8ℓ/(κ'H')))/2. The guaranteed coefficient of this bound alone is c_cert=√r_s u/(√π λ). This is slightly stronger than the original coarse λ bound. Define its zero-penalty value c0=u√(κ'H'/2)/π^(3/4), so c_cert≤c0. Since u≤min(T,H0)/(ζH0) and κ'≤1/4, the ideal bound obeys

c0² ≤ κ'T/(2ζ π^(3/2)) ≤ 27/(32π^(3/2)), using T<9, ζ≥4/3.

## 2. Parameter-uniform obstruction, even discarding every cost except prior anisotropy

Suppose c_cert≥c_*=.35997 for some r_s≤75. In particular c0≥c_*. The exact λ quadratic equation gives B=λ−k²/λ for k²=2ℓ/(κ'H'), and λ≤L=u√r_s/(c_*√π). Since x−k²/x strictly increases for x>0,

B ≤ L[1−c_*²/c0²].

Use only rational elementary bounds π>3.14, √π>1.77, hence π^(3/2)>5.5578; c_*>.359; √75<9; u≤3/4. Then c0²<.152 and c_*²/c0²>.128881/.152>.84, making the right side <9(3/4)(.16)/(.359×1.77)<2.

But c0≥c_* requires ζ ≤9/[8π^(3/2)c_*²]<8/5. Also H0<11: if H0≤T it follows T<9; otherwise u≤T/(ζH0) and c0²≤κ'T²/(2ζπ^(3/2)H0), yielding H0<81/[8(4/3)5.5578(.359)²]<11. Consequently ρ=(3ζ−4)/2<2/5 and R_p²=ρ/(8+4ρ)<1/20. Therefore even the isolated previously proved anisotropy cost satisfies

B ≥ B_a = 4/(3R_p² ζ² H0^(1/3)) > 4/[3(1/20)(8/5)²(5/2)] = 25/6 > 2,

using H0^(1/3)<5/2. CONTRADICTION. This is a strict simple rational obstruction to the *entire stated sufficient aggregate formula* at the supplied finite range, including optimized slack, cutoffs and coefficients, even with all trace-tail, clipping, derivative and z² penalties set optimistically to zero and S=0. It is NOT a no-go theorem for the true Hamiltonian, different field inequalities, sharper treatment of the anisotropy loss, or other rigorous bound methods. No physical target calculation used.

## 3. One transparent fixed analytic diagnostic to show tail-constant scale

For an illustrative calibration near the ideal ceiling choose exact rational σ=1/2, J=11, η_l=η_u=1/20, U_l=11 and U_u=22; H1=181/20=9.05, H0=91/10=9.1, R_p=1/32, R_f=1/512, τ=1/2. These are source-independent fixed values: small slack and R_p,R_f preserve nearly maximal ideal coefficient; U cutoffs are the proven minimal convenient 11 and22 shell regimes, σ1/2 keeps close-gap positive without extreme radius. H1>T−S+η_u since T<9 and S≥0. Verify the close gap g=e^-3−7e^-11>0 since e^8>7. Both tail tolerances ≤η/2=.025 hold without floating proof: c=(a³Γ(3/2))^-1<1 (a³>6/5, Γ(3/2)>5/6); use e>2, √11<4, 1/(2√11)<1/2. Lower missing tail ≤7c e^-11[√11+1/(2√11)]<31.5/2048<.025. Higher no-close tail with x=11, k=5/4, ≤14√2 c e^(-55/4)[√11/k+1/(2√11 k²)]<94.5/8192<.025. Positive κ' is immediate from exact rational formula with η_f=1/512 (or bound 14η_f/(1−η_f)^4<1).

The following are approximate evaluations of only these fixed analytic constants for scale, not directed physical certificates, not a parameter sweep. Reproduce directly from the prior lemma formula and section1, using ρ=2/255, ζ=1024/765, H'=ζH0, κ' as above:

C=3.80925, c=0.90939, g=0.0496702, upper tail allowance5.2862e−5, lower tail3.6865e−4.
K_close≈1.22405e4; K_l≈4.77006e6; K_u≈3.76797e7; K_a≈8.89183e4.
κ'≈.2431104; H'≈12.180915; B_a≈364.990; B_z≈1.17161e6; B_d≈2.3515e4 using the sharpened dconst (original14 is worse).
Even the ideal zero-cost c0 with optimistic T=9, S=0 and chosen slack is only ≈.378885. With proven T>8.5, S<.55 under FORCE d>3a, conservative v=8.5−.55−.05=7.9, u≈.648556, B≈4.28914e6, analytic coefficient of this formula at the global diagnostic cap75 about 7.39e−7 (smaller for lower r_s). This is only a coefficient estimate of the sufficient formula, not an evaluated catalogue row. A simple exact ceiling for the same fixed diagnostic is c_cert≤√75/(√π K_l) since B≥u K_l. β_l²≥2C c²×(2/5)11^(5/2)>1 (e.g. C>2, c>1/2, 11^(5/2)>11, enough); K_l≥β_l²/(1/40)^2>1600, giving c_cert<9/(1.77×1600)<.004, independently proving the fixed diagnostic negligible. The parameter-uniform contradiction in section2 is much stronger and avoids approximate arithmetic entirely.

## 4. Genuine next mathematical bottleneck

Linear trace tails solve a structural sqrt(Dbar) problem but not finite materiality. No need to test more cutoffs or merely sharpen the derivative constant: section2 proves the prior aggregate anisotropy term B_a alone cannot coexist with its own ideal coefficient requirement at r_s≤75. A genuinely distinct bound must eliminate/reduce the R_p^-2 anisotropy penalty or replace its global worst-case conversion into A/q deficit (e.g. angular Gaussian localization with a directly weighted tensor row or sharper collective constrained move proving near-isotropy from local compatibility). The exact earlier negative-curvature condition only forces ζ≥4/3; proving stronger angular control remains a separate problem. The current trace-tail constants themselves are also costly at small slack. No record, new target interval, phase or global crystallization claim; source-only diagnosis and no external write.
