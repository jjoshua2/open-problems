# Wigner weighted shortfall and variable disks: polynomial close penalty instead of exponential count

Independent source-only lemma, no catalogue/target evaluation. Builds on exact RIGIDITY.md Git3d213c83ec7d72744a53bd8e9632aab6e00c03b5 at ba4097d528fdbd5b33915b72d8e44c676bd4b4eb, especially §5 equation(5), weighted arbitrary-subset e7597fe8252827fd576a6261dff27322764f35c7ecac742576389924814da123, retained-disk tensor tail fca9360944564697669653ecd9a44296ed676939c52affc28d0e7ae4df51a8ae, annulus contrast b85b758f28ce114f84407d1823fd2a4f6ed9760259d0bde038e0e2463325dbf0. This new proof additionally relies on RIGIDITY §5's use of explicit AtomicConstruction coefficient bounds in the primary theorem, not just existence of a sharp Gaussian minorant. Numerical constant in (5) is not known here. No finite claim.

## 1. Fixed shortfall squared charge; exponential count not intrinsic

For each tag define s_min,i as its minimum squared separation normalized by a² over all off-origin images, including own translations, and u_i=(1−s_min,i)_+ ∈[0,1]. For distinct finite periodic configuration the minimum exists and is positive. RIGIDITY §5 (5) proves for one fixed d=1/(U+1)>0 (sufficiently large fixed U, independent of desired close-radius threshold) and finite C5:

overline Σ_{|s−1|≤d}(s−1)^2 ≤ C5 D.

Use d<1/2 without loss by shrinking already proved band. For tags with s_min≥1−d, u_i² is zero or one summand in the left side. For the deep tags B={s_min<1−d}, apply the previous close-tag Gaussian estimate at fixed threshold σ_d=√(1−d), NOT at σ approaching1. Choose fixed J≥11 satisfying Jd>log7+1−d, g_d=e^(-(J+1)(1−d))−7e^-J>0. Then p_B≤K_deep D, K_deep=K(3C√(J+1),√[2C(1+7e^-J)√(J+1)],g_d), with C=2a√π and previous exact quadratic K. Since u²≤1, it follows

overline u_i² ≤ C_short D, C_short=C5+K_deep.

C_short fixed independent of any later σ. Consequently close fraction for s_min≤σ² is ≤C_short/(1−σ²)^2 D. Can always use min(previous K_close, new polynomial bound). The prior single-Gaussian count construction is intrinsically exponential *in its own sufficient coefficient*: its gap requires J(1−σ²)>log7+σ², and K≥β²/g² grows exponentially as σ→1. But this is not intrinsic to close-defect control: fixed direct-space slack (5) yields the polynomial threshold dependence above. Numerical C5/d/K_deep may still be huge or unquantified; no claim that the polynomial expression is already smaller at specific σ or reaches finite materiality. A useful finite comparison needs explicit primary minorant slack curvature at a moderate fixed scale and sharper deep-tag control.

## 2. Variable-radius disjoint disks, charge weighted lost mass rather than every close label

Fix 0<σ<1, h0=σ a/2, δ=1−σ². Give every tag/image its own disk radius

h_i=min(h0,a√s_min,i/2), w_i=(h_i/h0)^2=min(1,s_min,i/σ²), ω_i=1−w_i.

All such disk interiors disjoint: each endpoint radius≤half its separation from the other, including translations. No hard close-tag deletion. If u_i≤δ then ω_i=0; otherwise ω_i=(u_i−δ)/σ². Since (u_i−2δ)^2≥0, we have pointwise ω_i≤u_i²/(4δσ²). Thus

bar ω ≤ K_ω D, K_ω=C_short/[4(1−σ²)σ²].

This dependence is inverse-first-power in 1−σ² (for σ near1), not inverse-square count and not exponential. It measures only actual lost disk area, including barely short distances proportionally.

Weighted Gaussian subset inequality: for any weights 0≤ω_i≤1 fixed in given configuration, layer cake ω_i=∫0^1 1_{ω_i>t}dt applies the earlier arbitrary-subset |∫ f e_B|≤α_f D+β_f√(p_B D) to each subset. Integrate, using ∫ p_B=bar ω and ∫√p_B≤√bar ω by CS. Hence weighted e_ω(t)=N^-1Σ ω_i(y_i(t)−m(t)) obeys the same integrated bound with p replaced by bar ω. No measurable choice of minorant and no requirement that weights independent of coordinates; they are fixed while integrating Gaussian scale t. Explicit measurability of distances/minima and finite label layer cake.

For any tag i and far cutoff L>h0, use previous subharmonic f_e(x)=2(e·x)^2/r^5. On disk of tail neighbor j, subharmonic mean gives w_j P(x_ij)≼(πh0²)^-1∫_{disk_j} P (since area ratio w_j). All variable disks disjoint and lie exterior to L−h0. Thus pointwise

Σ_{r≥L} w_j P(x_ij)≼ [2/(h0²(L−h0))]I = C_L I.

Remaining weighted loss Σ_{r≥L}ω_j P is PSD. Its scalar trace half is weighted inverse-cube tail. Reversed periodic incidence converts its tag average to weighted row sum with weights ω_j (include own images safely on both sides). As in previous lemma put U_L=(a/L)^2, b=1/(a³g), g=∫0^1√s e^-s ds, M_U=b(8√U+2√π U), α_U=3C b U, β_U²=2 C b²[(2/5)U^(5/2)+(8/3)U^(3/2)+√π U²]. Low-scale Gaussian integral dominates r^-3 for r≥L. Weighted row lemma and barω≤K_ωD give

overline[(λmax P_tail,all−C_L)_+] ≤ 2[K_ω M_U+α_U+β_U√K_ω] D.

Same pointwise C_L cap as previous retained disk proof, but weighted loss and inverse-first-power shortfall dependence; no binary count of every close neighbor/tag. The bound holds in expectation and no summability beyond positive inverse-cube tail needed. Can similarly bound average weighted annulus count via r≤L implying w-loss count≤e^(t L²/a²) y_ω(t), integrating a fixed compact t interval and reversed incidence. All directions and field configurations allowed.

## 3. Optional local soft-arc angular extension, no hard removal

This exact auxiliary inequality is compatible with annular angular occupancy but not required for tail theorem. Consider ALL off-origin neighbors in annulus [r_-,L) with width d_r=L−r_-<2h0 and L≥2h0. Their variable disks imply mutual distances≥h_i+h_j. Cosine law gives smaller angular gap at least F(h_i+h_j), where F(x)=0 for x≤d_r, otherwise F(x)=2asin(sqrt(x²−d_r²)/(2L)), x≤2h0. Let x0=2h0, x1=(x0+d_r)/2. On [x1,x0], derivative bounded by

M1=x0/[L sqrt(x1²−d_r²) sqrt(1−(x0²−d_r²)/(4L²))].

Choose M=max(M1,F(x0)/(x0−x1)). Then F(x)≥F(x0)−M(x0−x) for all 0≤x≤x0 (on low interval RHS≤0, elsewhere MVT). Set α0=F(x0)/2, α_j=max(0,α0−M(h0−h_j)); each positive arc centered in direction θ_j of half-width α_j has disjoint interior, because any two positive half-widths sum≤F(h_i+h_j). Angle at most π/3 because L≥2h0. Put s0=sin(2α0)>0, s_j=sin(2α_j)∈[0,s0]. Integral exp(2iθ) over these arcs yields |Σ s_j e^(2iθ_j)|≤2π−2Σ α_j by complement length. Physical P_ann dominates L^-3 Σ2(s_j/s0)u_j u_j^T. Its minimum eigenvalue is thus at least

L^-3/s0 [Σ(s_j+2α_j)−2π]_+.

Since h0−h_j=h0(1−sqrt(w_j))≤h0ω_j, angle loss α0−α_j≤Mh0ω_j and sine loss s0−s_j≤2Mh0ω_j. For actual annular count n this gives direct lower

λmin(P_ann) ≥ L^-3/s0 [n(s0+2α0)−2π−4Mh0 Σ_ann ω_j]_+.

Uniform all-h0 case reproduces prior uniform arc bound, now soft actual losses rather than eliminating each close direction. Average last term linear D via weighted annulus count above. If a separate weighted radial occupation n≥n0 outside a linear-defect set is supplied (e.g. previous positive contrast theorem for retained subset; all-neighbor n≥retained n), this angular relation uses polynomial/weighted shortfall rather than requiring all neighbor directions fully retained. No direction assignment to global lattice, no K_deg in this angular step. Need separate smooth weighted tensor subtraction and useful numerical C_short to affect finite force bound; no claim of quantitative sufficiency here.

## 4. Scope and next useful check

This proves an actual dependency improvement: with the previously proven local quadratic slack, the close threshold does not intrinsically demand exponential divergence; even the all-disk far angular envelope can be paid by actual shortfall area rather than count. But direct numerical C5 was explicitly absent in pinned RIGIDITY §5, and the deep band chosen by its unknown U may have a huge fixed cost. Therefore no current finite coefficient or stronger energy bound follows, and the previous signed-patch K_deg tradeoff remains a separate obstruction. The useful next task is obtaining a uniform, explicitly directed lower bound for primary direct-space slack on a fixed near/deep band at moderate t, perhaps using the actual AtomicConstruction coefficients instead of its asymptotic curvature big-O. Do not optimize catalogue parameters without that missing theorem/evidence. Independent mathematical review required; no numerical target or publication.
