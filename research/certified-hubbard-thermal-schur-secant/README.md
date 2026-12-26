# Exact finite Gibbs transfer of projected-sector Schur probability through sharp energy secants

This extends independently audited finite ground-state block Schur proof (research/certified-hubbard-projected-sector-schur-probability, commit ecf24fbd9249f3fed74094bb3e3954e22a52cbb2, author bdde2645f63890e20ca56b155ee36156abefd8d7, independent456a0886f2ab8fbe54be02c33f6a71370fa88675). No use of pending J1J2 Hamming proof here. Actual fixed species Hubbard periodic square64, same fifteen f25/28/32 and actual U rows. No changed Hamiltonian, no mean-energy ground support assumption.

## Exact general finite-Gibbs lemma
Given Hermitian finite sector H, projection P, Q=I−P, operator floor PHP≥L P, cross norm squared≤B≥0, and ground variational upper U. For each individual eigenstate E, rigorous projected eigen-equation gives p(E)≤c(E), where c(E)= B/(B+(L−E)^2) for E<L, c(E)=1 for E≥L, and for B=0 define c=0 below L and1 above. For E≤U, monotonicity yields c(E)≤c(U). Suppose a=L−U>0. If E=U+t, 0<t≤a, d=a−t∈[0,a], then secant slope [c(U+t)−c(U)]/t = B(a+d)/[(B+a²)(B+d²)] for B>0. This ratio is maximized at d*=sqrt(a²+B)−a if d*≤a (equivalently B≤3a²), otherwise d=a. Derivative numerator B−2ad−d² has correct sign. For t≥a, slope is (1−c(U))/t≤a/(B+a²), already included at d=0. Hence global one-sided affine majorant c(E)≤c(U)+κ(E−U)_+:
- B>0, 3a²≤B: κ=2Ba/(B+a²)²;
- B>0, 3a²>B: κ=(a+sqrt(a²+B))/(2(B+a²)); exact upward sqrt enclosure.
- B=0: choose κ=1/a (covers discontinuity).
- L≤U: return c0=1, no strict bound.
This is a tight one-sided secant through the certified anchor U (before upward rounding), not Jensen using c(E) which is not globally concave (explicit counterexample B=1,L=4,E=0 or2 with equal probabilities, mean1: mean c>c(mean)).

For Gibbs on the exact finite sector of dimension D at T>0, diagonalize H and use spectral probabilities; arbitrary degeneracy included. Then ⟨P⟩_T≤c(U)+κ⟨(E−U)_+⟩_T. Since all E≥E0 and U≥E0, excitation expectation ≤E(T)−E0. Gibbs variational principle F(T)≤E0 (ground pure trial, any degeneracy) and E(T)=F(T)+T S(T)≤E0+T lnD. Thus p_T≤min(1,c(U)+κ T lnD). All energies physical total and kB=1. No assumption that arbitrary low-mean-energy state satisfies ground block theorem, nor use E(T) in c without the secant. This general bound holds for any density for which excitation mean is separately bounded; here exact canonical Gibbs. In case of disjoint pattern-family event supports with prior independently proven p(E)≤max_i c_i(E), the upper line max c_i(U)+max κ_i·(E−U)_+ is valid, but not used in this packet. 

## Finite Hubbard exact transfer
Use all30 actual independently audited ground event rows exactly: D=0 (no electronic doublons) or D=f (all electrons onsite paired), plain unshifted Hubbard fixed Nup=Ndn=f. Dimension D_sector=binom(64,f)^2 exact integer. lnD upper computed by integer bit-length range reduction D=2^k x, x∈[1,2), with ln x=2 sum_{j≥0} z^(2j+1)/(2j+1), z=(x−1)/(x+1)∈[0,1/3]. First32 terms and geometric denominator tail exact, ln2 same method. Upward quantize 1e−20. Positive square roots upward rational grid1e−20. Use all eight T=.01,.025,.05,.1,.2,.5,1,2. For each, exact rational affine probability capped at1 and display ceiling1e−9. 240 rows (158 strict and82 nonwins, includes four original nonpositive ground gaps), no true transition temperature. Sufficient strict T satisfies T<(1−c0)/(κ lnD_upper) if positive, not claimed actual threshold. Store exact row.

At half U2 P(no-doublons)≤.263804060 at T=.01, .418950413 at T=.1; half U8 P(all onsite paired)≤.037779288 at .1, .161225121 at .5, .315532412 at1 and .624146995 at2. Half attractive −8 by actual separately computed same-geometry counterpart has reversed event caps (no thermal PH transfer assumed). nf28 U−4 P(no double)≤.215765097 at .1, .502684617 at .5, .861334018 at1. These are literal measurement probabilities for the specified finite fixed-species Gibbs states, not SC, ODLRO, phase, gap, thermal transition or TDL claim; not actual probability estimate. No grand-canonical transfer. 

Replay node verify.js > replay.json; cmp replay.json rows.json. Exact BigInt rational only, 2020 sample secant controls incl B=0 and nonpositive-gap and explicit Jensen counterexample; analytic derivation governs all real E not just samples. Independent peer requested, no branch edits.
- verify.js: a68b0461d614247d43188b6e07c46a01a04b58ba
- rows.json: 468d02bc3ab704764a20ff5ec33eab169a25d9cb
- ground_rows.json: e7929d4a087c2e1fb3807008bb82ebe49eedb8c7
