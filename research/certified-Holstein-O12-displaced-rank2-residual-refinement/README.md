# O12 spinful Holstein displaced-local-polynomial + coherent residual exact upper refinement
Author proof, independent audit pending. Actual official open chain12 fixed2+2, t=ω=g=1, unshifted density coupling no zero point, source pin/live SHA7fdfe02a257a455c948356521a94597d23d79205, nominal DMRG−10.782 total no reported sigma. Prior author and independently validated coherent residual U−10.665625388792; existing full oscillator L−11.9956975309 preserved. Predeclared U≤−10.685625388792 (gain≥.02) and stretch U≤−10.762 (within .02 of nominal comparator). Exact new U−10.688450489320, primary PASS with strict gain .022825100528, stretch FAIL (remaining .093549510680 above nominal). No new nominal record, no lower improvement or Temple interval. Full interval [−11.9956975309,−10.688450489320], width 1.307247041580 total t. S2 excitation gap strengthens arithmetically to .342503737847 using prior exact S=2 floor−10.345946751473; S=0 unique finite ground proof unchanged. S1 square floor−11.947998576544 still nonwin. No phase/TDL claim.

## Numerical controls (proposal only)
Previous exact coherent residual 4D replay −10.6656253887734. Adding one of seven global conditional profile vectors plus Hψ: p=(.3,.22,.07,.03) −10.66799450, (1.1,.03,0,0) −10.66614499, (.65,.24,.06,.01) −10.66606344; nonlinear double-occupancy term e*n_i(n_i−1)/2 with (.45,.16,.05,.015,e=.4) −10.66564305, (.6,.18,.05,.01,e=−.4) −10.66577159, nearest-pair density coefficient f*n_i(n_{i−1}+n_{i+1}) with (.5,.14,.04,.01,e=.1,f=.18) −10.66801460, (.75,.10,.025,0,e=.4,f=−.12) −10.66577152. All fail primary gate. Independent electronic q per profile optimized projected coherent basis with 2,3,4,5 profiles gives −10.40553085,−10.40865922,−10.41709763,−10.42247236 without residual; also nonwins. Conditional displaced single-phonon state at p1 −10.49285238, mixed into previous 4D −10.67257438, fails .02. Controls p2 −10.14288515, (.7,.12,.03,0) −10.41454886, (.4,.25,.08,.03) −10.38446670, (.5,.14,.04,.01,.1,.18) −10.46387030. These are numerical proposals, not rigorous no-go claims. New local full displaced rank2 polynomial proposal −10.66710417094, exact standalone U−10.667104170940: strict tiny gain versus old but fails main gate. Combining old 4D and this distinct local polynomial basis obtains −10.68845048933 numeric and exact upper below. Numerical generalized Ritz weights rounded to integer coefficients for checker. Learning: arbitrary global coherent displacement variants nearly saturated, but a local oscillator excitation description complements them; no assertion of unique ansatz.

## Physical trial and exact overlap
Same electronic basis and source gauge as prior audited O12 coherent residual proof. Global phonon parity changes original source +n(b+b†) to −n(b+b†). Open CAR hopping all −1 for fixed2+2; electronic 4356 configs, 14520 undirected hops. H_x=N_ph−n_x·(b+b†). Profile p1=(537,169,49,13)/1000 and p2=(850,90,20,0)/1000, α_xi = a n_xi+b(n_{i−1}+n_{i+1})+c(n_{i−2}+n_{i+2})+d(n_{i−3}+n_{i+3}); zero outside. Real normalized product coherent |α_x>. ψ1,ψ2 previous frozen integer coherent states with coefficients q (see prior packet). New χ = Σ_x |x> Σ_{|m|≤2} q_{xm}(b†−α_x)^m |α_x>; raw integer q, 91 local monomials ordered vacuum,12 singles, then 78 pairs i≤j lexicographic. This is not a physical oscillator truncation; each displaced monomial has full original number-basis support. For raw monomials norm²=f_m=∏m_i!, equal2 for same-site pair, 1 otherwise. Candidate q proposed via normalized local basis Lanczos (100 two-pass recurrences, 396396 dimensions), then each coefficient divided by sqrt(f_m), multiplied 10^10 and rounded to integer. Numerical proposal only, q frozen exactly below. No numerical eigensolver premise in upper.

Final unnormalized Ψ=518650 ψ1 +62895 Hψ1 +178622 ψ2 +45681 Hψ2 −607355 χ. Exact norm and energy by linear combination of old 4D, χ diagonal, and cross. Previous coherent residual exact checker handles old 4D contribution (with new coefficients). For χ on x, displaced operator a=b−α_x gives H_x=N_a + (α_x−n_x)·(a+a†)+α_x²−2n_x·α_x, diagonal (|m|+α²−2nα) f_m, adjacent polynomial coefficients multiplied by f_{m+e_j}; no truncation contribution from outside trial because Rayleigh expectation only, not eigenvalue proof.

For displacement β−α=δ, exact inner overlap in raw basis:
D(α)†D(β)=exp(−||δ||²/2) exp(δ·a†) exp(−δ·a).
Lowering exp(−δ a) on raw polynomial yields coefficients u0=v0−δ·v1+Σ_{i≤j}δ_iδ_j v2_ij, u1_i=v1_i−2δ_i v2_ii−Σ_{j≠i}δ_j v2_min,max, u2=v2. Raising gives w0=u0, w1_i=u1_i+δ_i u0, w2_ij=u2_ij+δ_i u1_j+δ_j u1_i+δ_iδ_j u0 if distinct; w2_ii=u2_ii+δ_i u1_i+δ_i²u0/2. Inner with left q raw multiplies f_m. Exactly valid arbitrary rank≤2 bra/ket; no higher degree needed in expectation after raising. All normalized displacement overlaps including exp factor retained.

χ−old cross: old term (c+p·b†)|β> becomes shifted polynomial coefficients v0=c+p·β, v1=p, v2=0. For same-electron H_x applied to this ket in displaced β basis, E=β²−2n·β, z=β−n, V0=E v0+z·v1, V1_i=(E+1)v1_i+z_i v0, V2_ij=z_i v1_j+z_j v1_i distinct, same V2_ii=z_i v1_i. Thus H action creates at most rank2 and exact cross contraction reduces to above displacement formula. Hopping contribution −overlap for each adjacent x,y. Real Hermitian cross appears twice. No approximations to overlap or residual.

Exact integer scales: D=1000. Old norm/energy group denominators D^4/D^6 from previous proof. Standalone χ norm is integer, H group denominator 2D^4 (δ=d/D, lower u scaled D², raise w scaled2D⁴). For old cross, shifted raw v0,v1 numerator with common D²; H action increases denominator to D⁴; then overlap transform adds 2D⁴. Aggregate mixed norm denominator2D⁶ and H denominator2D⁸. Sign-aware exact exp(−e/(2D²)) bounds degree61 odd lower, degree60 even upper, exact common denominators (2D²)^m m!, round at10^35 outward. Positive norm and negative H imply upper H_hi/(D² N_hi) and lower H_lo/(D² N_lo). Output intervals at10^12 outward:
{
  "interval": [
    "-10688450489321",
    "-10688450489320"
  ],
  "groupCounts": [
    14238,
    36665
  ],
  "norm": [
    "20000026987145169677240000273373138532296048691218401201321691985299420030795200000000",
    "20000026987145169677240000273373138771088617581701064519671307875735637558732800000000"
  ],
  "ham": [
    "-213769298237166194124496750521265518588368927184890404297927039013239808023992823304000000000",
    "-213769298237166194124496750521265515575604572983602028299040202903321260765498591688000000000"
  ],
  "maxE": 6133000,
  "count": 591184,
  "rank2Interval": [
    "-10667104170941",
    "-10667104170940"
  ],
  "rank2Norm": "100000000004166171484",
  "rank2Group": 5
}
Hashes SHA256 of ASCII JSON.stringify decimal-string arrays / sorted exponent group rows:
{
  "q2": "b1bb0db7aa5358c09eb6dde205b95daafd18903b1c0c2f38046af851297e1f2e",
  "oldQ": [
    "84362204851c7429986442d341e3256d7a76cac77f6141038cbc96ed63d6452e",
    "094751caa2ce70a5043bb4620163c9cbbc692c88391a96dc8f92b5399b683869"
  ],
  "groups": [
    "368e2b9df04bebcb23d864ff6184c63cd22e3824c3617ebaabafe4d4b47ff579",
    "4c401e6c96364bcd05da755dcf25e7aa4fbee60b94355a843d8a4299503b5227"
  ],
  "q2n": 396396
}
Frozen χ q has exactly reflection and spin-swap symmetry (100779 canonical values, zero exceptions). This is compression only, no restriction on physical ground or lower. Canonical reconstruction by min index over identity, spin swap, simultaneous reflection of electron masks and oscillator pair indices, both. Compressed signed zigzag LEB128 then base64, 11 chunks, readback hash verified:
{
  "codec": "signed zigzag LEB128 then base64, concatenate chunks",
  "canonicalCount": 100779,
  "noExceptions": true,
  "bytes": 307290,
  "b64": 409720,
  "sha": "fe00f739c0d69c31c094fe6b735192c25e6f7eb82533e52184d37a58da3243b8",
  "chunks": 11
}

## Frozen independent replay packet
- /agent_notes/o12_multiprofile_refinement_replay_20261227.js includes base, proposal, mixedExact, bounds, numerical multiprofile cross routines.
- /agent_notes/o12_displaced_twophonon_20261227.js numeric local2 proposal (optional, ~2 min; not necessary with q frozen).
- /agent_notes/o12_displaced_twophonon_exact_20261227.js exact2; accepts r.rawQ decimal strings to bypass any floating rounding, otherwise r.q numerical proposal.
- /agent_notes/o12_mixed_rank2_exact_20261227.js exactMixedRank2 (calls exact2 and prior mixedExact).
- /agent_notes/o12_rank2_canon_decode_20261227.js decodeRank2 and SHA256; concatenate /agent_notes/o12_rank2_canon_q_00_20261227.txt ... _10_20261227.txt exact chunks (read each up to 50000 chars). Manifest /agent_notes/o12_rank2_canon_q_manifest_20261227.json. decodeRank2(s) returns {rawQ,K,pairs}; verify SHA256 q hash above. Previous q chunks /agent_notes/o12_coherent_q_{0,1}_{0,1}_20261227.json verified same prior exact hashes; construct array oldPr=[{q:q1.map(v=>Number(v)/1e10)},{q:q2.map(...)}] (round recovers exact integer, or change checker to BigInt strings directly).
- Execute exactMixedRank2([.537,.169,.049,.013],[.85,.09,.02,0],oldPr,decoded,[518650,62895,178622,45681,-607355]) after loading definitions in same JS; compare exact receipt and hashes. No external VM needed. Numeric candidate selection code not required for certification. Independent audit should preferably implement alternate direct raw-polynomial normal-ordered overlap or integer moment checks and compare exact group hashes.
No registry/public edits. Full oscillator upper only; existing prior lower retained.