# Relative contraction of arbitrary disjoint regular stars and exact second/third shell unions
Source-only mathematical extension, no catalogue/target computation or finite claim. Based on collective relative-force and safe Taylor lemma v2 SHAbdf45df80c2d1486487552838ef42873aab8337587381f862eaa1d2ba1ecc7f7, actual triangle coverage SHA3770004e129b6105e13b99fc63640923bbfae6393c1edd7df3619aede9514681 and original FORCE periodic geometry. This supplies distance-sensitive longitudinal contraction estimates on regular floor-floor pairs beyond the nearest edge. It does not control non-floor or force-weighted dangerous incidences, and no full coefficient viability is asserted.

## 1. Common union force bound and exact outward correction

Use density-one triangular nearest spacing a, p0=a^-3. Good star means six actual neighbors within λa=6a/5, each radius within εa and cyclic gaps within ε of π/3. All source coordinates are literal lifts, not physical label IDs. For two distinct root coordinates i,j, r=ta, orient from i toward j as positive x, so ehat=(i−j)/r points in negative x. Let U be any common finite set of source lifts excluding the roots themselves, and include the actual mutual pair separately. The relative-force inequality of v2 gives
  ehat·(g_i−g_j)/r ≤ A_i+A_j−W,
where W is endpoint inverse-cube incidence within U and the mutual pair minus its actual longitudinal force difference divided by r. Mutual contribution to W is 4/r³. For any source coordinate k with dimensionless x coordinate x measured from i toward j, endpoints distances d_i a,d_j a, its exact W_k/p0 is
  (1+x/t)d_i^-3 +(2−x/t)d_j^-3.
This identity is from the actual Coulomb gradients, not a bound or a nearest-neighbor-only force approximation. The remaining physical source lifts are controlled by absolute difference inequality. Common source coordinates in U count once with both endpoint incidences; different translates of one physical label are separate source lifts. Own-image terms in full A are harmless and their total tagged force is zero. The complete gradient difference is absolutely convergent in the original periodic convention.

## 2. Disjoint regular stars, all orientations, explicit lower W(t)

Assume i,j good, t>2(1+ε), so two radius-a(1+ε) neighbor sets are disjoint and no root is a neighbor of the other. Take U their twelve distinct source coordinates. The sum of six unit ideal rays is zero. For each star align an arbitrary slot; actual dimensionless source vector differs from corresponding ideal vector by ≤6ε (one radius error, ≤5ε cumulative angular error). The sum of six actual local gradients has magnitude ≤72ε/(1−6ε)^3·a^-2 <90ε a^-2 for ε≤1/100, by derivative norm ≤2/|r|³ on each straight comparison. Thus the two stars' own local longitudinal force terms divided by r have absolute sum ≤180ε p0/t. Own endpoint inverse-cube incidence ≥12p0/(1+ε)^3.

For a near-i source with dimensionless vector w, its cross endpoint contribution to W/p0 is exactly (2−w_x/t)|t e_x−w|^-3; near-j symmetric by reversal. At ideal |w|=1, writing c=w_x,
  h_t(c)=(2−c/t)(t²+1−2tc)^−3/2,
  h_t''(c)=(24t²−6−3tc)(t²+1−2tc)^−7/2>0  for t≥2.
Each six ideal c values, in arbitrary rotated orientation, has mean zero. Jensen gives six-source cross sum ≥12/(t²+1)^(3/2), both stars ≥24/(t²+1)^(3/2). This is an exact orientation-independent lower bound, not an angular lattice alignment.

For actual w, let L=t−(1+ε)>0. The cross function gradient in w has norm bounded by
  t^-1 L^-3 +3(2+(1+ε)/t)L^-4
on each straight comparison (vector norms ≤1+ε). Multiply by 6ε for each of twelve sources. Therefore the full actual improvement satisfies
  W/p0 ≥ J(t,ε)
    :=12/(1+ε)^3 +4/t³ +24/(t²+1)^(3/2)
       −180ε/t −72ε[t^-1 L^-3+3(2+(1+ε)/t)L^-4].
This requires only the two good local stars, no common orientation/global lattice chart or assumption about other sources. It holds at arbitrary t>2(1+ε), including many periodic images. Off-shell force tail is never truncated; the common-union remainder bound controls it exactly.

For floor-floor q_i=q_j=H, v2 gives |b_i−b_j|≤2r and this new result gives longitudinal contraction ≤2−p0 J/H. At τ=1/4, if J/H≥13/(10p0), the pair is safe in v2 (u≥−7/40). Otherwise it still gives a distance-dependent radial remainder bound below.

## 3. Second and third ideal shell common unions, with actual perturbation

Generic ideal triangular coordinates basis e1=(1,0), e2=(1/2,√3/2), six nearest integer offsets (1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1), norm² m²+mn+n². Pair displacement d=(1,1) (t0=√3) or (2,0) (t0=2). Let N0=norm²(d), D(k,d)=2 k·d, an integer. For finite union of shifted six-stars remove roots, each unique source k contributes integer numerator 2N0+D(k,d) at squared norm n_i and 4N0−D(k,d) at squared norm n_j, denominator 2N0 times n^(3/2). Mutual adds numerator 8N0 at n=N0. Exact finite coordinate census (including shared source coordinates once) gives:
  d=(1,1), N0=3: n:numerator = 1:72, 3:24, 4:48, 7:60.
  d=(2,0), N0=4: n:numerator = 1:96, 3:56, 4:32, 7:72, 9:40.
Hence W2/p0=13+4/(3√3)+10/(7√7)>143/10; W3/p0=12+7/(3√3)+1/2+9/(7√7)+5/27>1451/100. Both strict inequalities follow √3<26/15 and √7<8/3.

For actual local geometry, suppose i,j have a common good neighbor k and are both good, offshell r>λa. At k their two rays are separated by k0 cyclic slots, 1≤k0≤5. If k0=1 or5, normalized chord differs from ideal 1 by ≤12ε (each aligned slot error≤6ε), so for ε≤1/200 it would lie within λ and contradict offshell. Thus k0=2,3,4, corresponding ideal t0=√3 or2. Align at k. Actual i,j positions each within6εa of ideal roots, so relative separation vector differs by ≤12εa. Each i/j star has its reference ray toward k, whose orientation differs from ideal by ≤5ε; its other rays differ by at most an additional5ε. Thus each actual i/j neighbor vector relative its own center differs from the ideal vector by ≤11εa. Each source coordinate relative k differs by ≤17εa, and relative to the other center by ≤23εa.

For ideal distinct slots, actual lift coordinates cannot coincide because errors total≤34εa<a. For slots shared in ideal geometry, both candidates are within a(1+23ε)<λa of the other root at ε≤1/200, hence actual members of both good stars. If they were distinct, they would be two points within 34εa yet both neighbors in one good star. But any two neighbors there have angle separation at least π/3−ε, radii within ε, and hence distance ≥2a sin((π/3−ε)/2)−2εa > (1−3ε)a >34εa (use sine Lipschitz). Contradiction. Thus ideal shared source coordinates merge exactly in actual union. Nonzero repeated physical labels at distinct translates remain distinct source coordinates. Union excludes mutual roots (offshell).

A conservative actual perturbation bound is W_actual≥W_ideal−7000 ε p0. Details: each endpoint vector error ≤23εa, use weaker ε≤1/100 for lower comparison length≥.77a; inverse cube error ≤69ε/(.77)^4 p0<197ε p0. Force vector error ≤46ε/(.77)^3 a^-2<101ε a^-2. Separation r/a≥√3−.12>1.6 and direction deviation ≤24ε/√3<14ε (normalized vector inequality). Dividing by r and comparing with t0 adds force-error term <64ε p0, direction term <9ε p0, denominator term <5ε p0, total <78ε. There are at most24 endpoint terms (two six-stars), sum <6600ε p0. Mutual 4/t³ error ≤144ε/(1.6)^4 p0<22ε. Thus 7000 ample. This is coarse but rigorous.

For q_i=q_j=H floor, each such actual pair therefore has |b_i−b_j|≤2r and longitudinal contraction ≤2−(p0/H)(W2/p0−7000ε) or W3 analog. The actual all-good nearest result already gives W1/p0=51/4+10/(3√3)−800ε. These local two-shell identities do not require a global graph ball, and source slots are checked directly by common-neighbor geometry.

## 4. Use a distance-sensitive signed remainder rather than all-or-nothing safety

The v2 safe signed Taylor proof actually yields the following extension on |d_e|≤r_e/2 and u=ehat·d_e/r_e≥−1/4:
  1/|r_e+d_e| ≤1/r_e−ehat·d_e/r_e²+(1/2)d_eᵀH_e d_e
               + C_e |d_e|²/r_e³,
  C_e=max(7/33,(-u)_+/(1+u)).
Indeed the convex-in-transverse-square endpoint at full |d|=r/2 used C=7/33 and polynomial P. It holds for u∈[-1/4,1/2]: append Bernstein row for interval [-10,-7]/40,
  60825792000000,60382279680000,59337544320000,57809830886400,55901464385280,53701898365440,
using exactly the v2 denominator 10·40^5. All other rows v2. At zero transverse component, exact radial remainder is −u³/(1+u), so use C_e stated. This does not require every regular offshell pair to meet −7/40 exactly; a controlled increment may be paid at its actual pair weight, instead of assigning full adaptive dangerous noise.

For floor pairs above, use u lower bound −τ max(0,2−W_lower/H). If this is ≥−1/4, define distance/shell C_e by that bound. The actual periodic energy sum can then charge
  Σ_regular C_e |d_e|²/r_e³ ≤ 2τ² Σ_i |b_i|² Σ_{regular incident e} C_e r_e^-3.
This is a precise site-weighted shell reserve, rather than one universal C_worst for every regular pair. For example near-shell regular contributions use the much larger W1,W2,W3, whereas disjoint tail uses J(t,ε). To complete a competitive descent one needs a uniform actual site-weighted sum bound relative to q_i, and separately the non-floor/irregular force-weighted dangerous-incidence reserve. An exact sitewise bound on A plus a verified core several-shell census could in principle reduce the regular weighted reserve; existing unweighted near radial/angular defect moments do not prove the needed force correlation. No numerical H, ε, τ or catalogue fit performed; τ=1/4 retained from v2. No finite energy or phase conclusion. Independent review required.