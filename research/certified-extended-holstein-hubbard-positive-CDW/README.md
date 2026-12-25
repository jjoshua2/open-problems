# Credited positive finite-T checkerboard charge order in off-list extended 3D Holstein–Hubbard

Primary source: Tadahiro Miyao, arXiv:1601.00765v3 (12 Sep 2016), https://arxiv.org/pdf/1601.00765v3 , esp Eq2.1, Lemma3.2, Definition3.3, Proposition3.14 and Cor3.15 Gaussian domination; source Thm2.2 is positive long-range charge order in d≥3 for sufficiently large nearest-neighbor repulsion/phonon coupling and low T. Here explicitly mapped physical parameters and rederived quantitative mode/entropy estimates, not original theorem discovery. Important source convention issue documented below. Exact checker fed2aaa02efa2a8d19dcc6bbc763c8a0c6e52f4d PASS. Independent mathematical review required.

## Result and exact scope

Off-list extended model, cubic d=3, periodic torus of side 2L with L odd as in source reflection theorem, full electron Fock grand canonical thermal trace with μ=0 in centered convention, harmonic phonons unrestricted:
H=−t Σ_{<xy>,σ}(c_xσ†c_yσ+h.c.) + U_q Σ_x (n_x−1)^2 + W Σ_{<xy>}(n_x−1)(n_y−1) + g Σ_x(n_x−1)(b_x+b_x†) + ω Σ b_x†b_x.
Each unordered nearest-neighbor bond once, t=1, ω=1, U_q=1, g=2, **W=16**, energies in t units, kB=1. For every fixed 0<T/t≤2,
liminf_{L odd→∞} ⟨M²⟩/N_s² ≥ 7543/32640 = .2310968137...,
M=Σ_x η_x(n_x−1), η_x=(-1)^{sum coords}, N_s=(2L)^3. This is macroscopic checkerboard density order (positive zero-mode weight), not mere local covariance. Full Fock GP mean half filling by simultaneous bipartite species particle-hole and b→−b symmetry. **No fixed canonical sector theorem** transferred: reflection positivity proof uses full trace. No claim actual transition value or other phases. This is an explicit **extended nearest-neighbor interacting model outside actual QMBL pure Holstein (W=0)**. Pure Holstein actual square n=.5 or1, ω1, g1 or.7 and W=0 (pinned square source raw separately in prior square T9 audit, not in 16-chain source packet), so no actual QMBL CDW positive-order theorem follows. Dimensions d≥3 required for this IR argument at T>0; no square d2 transfer.

## Source convention and credited Gaussian domination

Miyao v3 Eq2.1 explicitly writes U(n−1)^2 and g(n−1)(b+b†). Eq2.7 prints U_eff=U−2g²/ω, but the physical square completion for that stated U coefficient is U−g²/ω. The factor 2 is instead for usual on-site Hubbard coefficient U_H multiplying n_up n_down, since (n−1)^2=2 n_up n_down−n+1: U_H=2 U_q. Source Eq3.9 displacement b→b−gq/ω gives ω b†b + gq(b+b†)→ω b†b−g² q²/ω, proving this exactly. We do not plug physical U_q into source printed Eq2.7 or use its potentially inconsistent Thm2.2 numerical expression. We use its **post-LF** Gaussian domination Cor3.15 for explicitly specified H'' below, and derive physical normalization from scratch. Source Eq3.13 oscillator coordinate writes zero-point constant; our choice K=ωN_b differs by scalar per site and all estimates/partition ratios indifferent to it. Source alpha phase form produced by LF plus oscillator quarter rotation, exact unitary. 

After LF and bipartite zigzag particle-hole on both species at odd sites (source Lemma3.2), transformed q_x=n_x−1 corresponds to original η_x(n_x−1); transformed Hamiltonian
H''=K+T''+u Σ q_x²−W Σ_{<xy>}q_x q_y
=K+T''−A Σ q_x² +(W/2)Σ_{<xy>}(q_x−q_y)^2,
u=U_q−g²/ω, A=dW−u, K=ωΣ b†b, T''=−t Σ_{<xy>,σ} (e^{−iα(φ_even−φ_odd)} c_evenσ† c_oddσ† + h.c.) (each bond oriented even→odd). α=√2 g ω^{-3/2}, φ=(b†+b)/√(2ω) in rotated LF convention. Site pair creation phases are unitary oscillator functions; no phonon projection. Here u=−3, A=51. H''(h) replaces q_x−q_y in gradient square by (q_x−h_x)−(q_y−h_y), real h; leaves −A q² unchanged. This is precisely post-LF Definition3.3, with actual coefficient u in place of symbol U_eff. Reflection source proof Prop3.10/Lemmas3.11–3.13/Prop3.14 uses antiunitary reflecting bipartite phase hopping, positive cross-boundary coefficients t,W, oscillator term, identical symmetric onsite q² coefficient on both halves, and L odd; no relation between that real coefficient and g needed. Applying Cor3.15 Gaussian domination gives Z''(h)≤Z''(0). Cross-bond square expands into local diagonal squares on each half plus −W product; include those diagonal terms in half Hamiltonians (source Lemma3.6 displayed decomposition lists only internal squares; the crossing diagonals can and must be included, reflection-matched and do not change DLS proof). This is a credited reflection positivity input for the exact post-LF model, not an independent reproduction of entire source antiunitary construction. No extrapolation to arbitrary seams/boundaries or W=0. 

## Improved local squared charge lower via exact free oscillator entropy

Let thermal ρ of H''. Reference σ=(I_e/4^{N_s})⊗e^{-βK}/Z_ph, Z_ph=(1−e^{−βω})^{-N_s}. Relative entropy nonnegative:
S(ρ)−β⟨K⟩ ≤N_s ln4+ln Z_ph.
Finite energy/entropy because K confining, other H'' interactions bounded finite volume; no oscillator cutoff. Each bond spin term in T'' norm t (pair creation plus adjoint with phase has norm1; electron source/target orthogonal projections, unitary Weyl phase). Thus ||T''||≤2d t N_s, not source looser 8d. Positive gradient square implies
log Z'' = S−β⟨H''⟩ ≤ ln Z_ph+N_s ln4+β N_s[2d t+A avg⟨q²⟩].
Trial all electron sites doubly occupied in zigzag variables (q=+1), phonons free full thermal state, gradient term zero, hopping expectation zero, electron entropy0. Gibbs variational yields logZ''≥ln Z_ph+β A N_s. Combine
avg⟨q²⟩ ≥ 1−(2d t+T ln4)/A.
Phonon entropy cancels exactly versus trial, unlike source vacuum trial with extra thermal phonon log. At T≤2 and ln4<7/5 (e^.7>2 by cubic Taylor), this gives ≥211/255.

## Physical Fourier normalization and nonzero-mode infrared upper

Define Laplacian L0 on cubic sites, (L0 h)_x=2d h_x−Σ_nn h_y, λ(p)=2 Σ_j(1−cos p_j). Inner product ordinary sum (not continuum factor). Modified H''(h)=H''−WΣ q_x (L0h)_x+(W/2)⟨h,L0h⟩. Differentiate credited Z''(h)≤Z''(0) twice at 0 along real h. For A_h=Σ q_x (L0 h)_x, normalized Duhamel (dimensionless time integral 0..1), zero mean (first derivative zero by max; equivalently charge inversion symmetry), obtain b_h=(A_h,A_h)_D≤⟨h,L0h⟩/(β W). Source Lemma3.16 may print different factor; this direct conservative factor derives exactly from shifted Hamiltonian as written. For nonzero momentum p, define f_x=e^{ip·x}/√N_s, Q_p=Σ f_x q_x, and choose h=f/λ; extend complex via real and imaginary parts (Duhamel of two selfadjoint observables real/symmetric, cross terms cancel). Thus b_p≤1/(β W λ_p). No missing (2π) normalization; discrete Fourier unitary. 

Compute c_p=β⟨[Q_p†,[H'',Q_p]]⟩. K, q², qxqy commute charge. Each pair-creation term P_xyσ with unitary phase satisfies [Q_p,P]=(f_x+f_y)P and [Q_p,P†]=−(f_x+f_y)P†. Hence double commutator term t |f_x+f_y|²(P+P†), norm≤t*4/N_s (P+P† norm1, phases commute charges). There are d N_s unordered bonds, 2 spins ⇒ c_p≤8d β t. Positive by spectral representation; no need sign of individual hopping expectation. This directly avoids source more conservative commutator estimate. For normal Q_p (commuting q_x, so symmetrized g_p=⟨Q_p†Q_p⟩), credited Falk–Bruch inequality (source Eq3.63–3.64) gives g_p≤ b_p+(1/2) sqrt(b_p c_p), using coth x≤1+1/x. Therefore
g_p≤ T/(W λ_p)+sqrt(2d t/(W λ_p)).
This is full finite-volume bound for each p≠0. For extra conservative check even doubling c_p to16dβt leaves positive result below.

Unitarity Parseval:
(1/N_s)Σ_p g_p = avg⟨q²⟩,
g_0/N_s=⟨M²⟩/N_s² in original variables. Thus lower zero-mode weight is local lower minus integrated nonzero-mode upper.

Rigorous normalized integral I=<λ^{-1}>_{[-π,π]^3} ≤π√3/8<11/16, using sin(|p_j|/2)≥|p_j|/π so λ≥4|p|²/π²; cube contained in radius √3 π ball, ∫ball |p|^-2=4π√3π, divide by (2π)^3. Finite nonzero momentum Riemann sums converge despite p0 singularity: shell k=max|integer grid indices|≥1 has ≤24k²+2 points, λ≥16k²/(2L)^2, normalized shell contribution≤26/[16(2L)], so small fixed physical neighborhood radius δ contributes O(δ) uniformly as L→∞, ordinary Riemann outside. By finite Cauchy, limsup average λ^-1/2≤√I≤5/6 since (5/6)^2>11/16. Exact rational π<22/7, √3<7/4 used for I; no approximate Green function integration. 

Thus for all fixed 0<T≤2,
liminf ⟨M²⟩/N_s² ≥ 1−(2d t+T ln4)/A − (T/W) I − sqrt(2d t/W) sqrt I
≥ 211/255 − 2/16*(11/16) − (49/80)*(5/6)
= 7543/32640 > .23,
since sqrt(2d t/W)=sqrt(3/8)<49/80. All exact arithmetic in checker. If replacing c_p upper by twice conservative16dβt, sqrt(4d t/W)=sqrt(3/4)<7/8 still gives floor 403/32640>0. Bounds monotone in T in range; no assertion actual thermal transition T=2. This is genuine positive macroscopic density order in GC off-list model. Exact oscillator EOM separately can translate positive normalized charge order into distortion order at fixed T if desired, not needed for claim.

## Other primary theorem and limitations

Miyao arXiv:2303.05667 corrected version, J Stat Phys191,36 (2024), correction DOI linked to 10.1007/s10955-024-03250-7, uses Pirogov–Sinai in extended Holstein–Hubbard. It has W>0 and 0<ε<W, effective standard Hubbard U_eff=U_H−2g²/ω, parameter region Se,ε, sufficiently small t, large β and ω, constants existential from contour proof; stated pure-state CDW coexistence corrected formulation. Not an exact quantitative pure onsite W=0 theorem. For W=0, above Gaussian domination shift disappears and Duhamel mode bound divides by W, unusable; in d=2 integral λ^-1 diverges at positive T. No extension by continuity through those singularities. Actual QMBL pure Holstein W=0 row has different geometry/couplings, so no claimed positive CDW or Tc for those rows; numerical QMC is not proof. Primary sources cited; no novelty claim for source theorem. No public edits.
