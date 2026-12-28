# Disjoint radial cusp screened lower for stretched neutral hydrogen chains

Four actual official open continuum Hchain/chain_{4,6,8,10}_O_R10_none, N fixed protons at spacing R=10 Bohr on a line, N electrons with N_up=N_dn=N/2. Exact source pin 8f93cdc52874c5da118c520485f6ce9b5d2eda16, raw source and Apache license bundled. Source SHA current and pinned verified independently. Exact prior registry pin 21ad36498ecf7682e50f1cebc4e97a430baa6fad, blob da4ecc13725717b9d6e8e498c59edeb45f14250c. All four previous floors −0.639795 Ha per electron. New exact floors about −0.51715/e:
  N4  −2.068595576132 (gain +0.490584423868 total)
  N6  −3.102792626887 (gain +0.735977373113)
  N8  −4.136989677641 (gain +0.981370322359)
  N10 −5.171186728396 (gain +1.226763271604)
Closes ~88% prior excess to neutral separated −N/2, still very loose relative microhartree binding. This lower proof is independent of any molecular variational upper archive, does not assign one electron per nucleus, and applies to all spin sectors (hence exact requested sector). No count padding beyond four actual requested chain lengths. Fixed R, not optimized atomization, no exact ground/literature best claim.

## 1. Exact failure of one simple direct H2 resolvent transfer

Electronic Hall–Post identity sum over each unordered electron pair of [h_i+h_j+(N−1)/r_ij]/(N−1) correctly allocates all physical kinetic, nuclear attractions and e–e interaction. If replace one-body potentials by convex balanced nuclear-pair decomposition preserving all N nuclear charges, every two-center subproblem has effective nuclear charges Z=N/2 at both centers (not 1 and 1). For a pair lower treating electrons as unrestricted distinct spatial coordinates, a normalized opposite-center product of exact charge-Z hydrogenic orbitals is an admissible variational state. Electronic own atomic expectation −Z², cross-nuclear attractions nonpositive, pair Coulomb expectation ≤1/d for nucleus separation d≥R by convolution of radial normalized densities and Newton; multiplied by N−1. Thus true unrestricted subpair energy ≤−(N/2)²+(N−1)/R. Even exact pair floors for this specific decomposition cannot give global lower above N/2 times that expression + actual nuclear repulsion. At N4 it is much worse than existing registry; grows worse with N. Exact diagnostic ceilings in hall_post_failure.json are not physical ground-state lower bounds. This rules out this naive charge-concentrating unrestricted pair approach, not every possible Pauli/many-center resolvent construction. Parent H2 single-pair proof cannot simply be summed under assumed permanent neutral electron assignment.

## 2. Keep exact electrostatic compact-smearing cancellation
Use previously independently audited continuum hydrogen-chain proof, full math copied PARENT_SMEAR_PROOF.md. Let φ be normalized uniform solid ball radius a=6 Bohr, electron or nucleus centered positive radial charge. v=φ*φ Coulomb convolution is positive-definite from Fourier |φ_hat|² 4π/k². Ball autocorrelation radial separation law p(t)=3 t²(4+t)(2−t)²/16 for dimensionless t∈[0,2], from overlap of equal balls; Newton gives v(r)=(6/5−t²/2+3t³/16−t⁵/160)/a within support, 1/r outside t≥2. Thus v≤1/r and U=1/r−v≥0, compact to r=2a=12. Exact electrostatic square for signed point measures with positive kernel v:
 sum_ee 1/r_ij >= sum_{i,A}v(r_iA) − sum_{A<B}v(r_AB) − N v(0),
with N charges each sign. Add all electron-nuclear attraction and physical nuclear repulsion:
 H>=Σ_i[-Δ_i/2−Σ_A U(|x_i−R_A|)] + Σ_{A<B} U(r_AB) −N v(0).
No Pauli assumption, no electron localization, no missing charge interactions. The discarded positive electrostatic square may contain further correlations; not used again. v0=6/(5a). 

## 3. New disjoint compact radial cusp supersolution, no IMS penalty
Let L=R/2=5, choose polynomial w(t) from exact rational coefficients in certificate.json with w(0)=1,w(1)=0. Build globally positive bounded f(x)=exp[−Σ_A ∫_0^min(|x−R_A|,L) w(s/L) ds]. Balls radius L are disjoint interiors (touching boundaries), so at most one radial derivative term is active. This is a global one-body supersolution, not localized electronic states or restricted support; f is bounded away from zero for finite N, smooth away from nuclei and sphere boundaries, C1 across each sphere since w(1)=0. Distributional Laplacian has no interface delta (normal derivative continuous), nuclear radial cusp has Δr=2/r locally integrable, w(0)=1 cancels the exact Coulomb singularity. Standard positive ground-state transform on compact tests, extends by H1 form density/Kato Coulomb, gives one-body floor inf H1 f/f. No normalization required for f and no IMS kinetic penalty.

Inside one ball around nucleus A, r≤L, log-derivative radial −w(r/L). Local expression
 H1 f/f = w'(r/L)/(2L)+(w(r/L)−1)/r − w(r/L)^2/2 + v(r) − sum_{B≠A} U(r_B).
The (w−1)/r polynomial removable at origin. Unlike old simple overlapping radial cusp profile, optimize this radial polynomial directly then exact global lower via Bernstein. No approximate polynomial proposal used as proof until exact test.

## 4. Sharper spectator pair bound, actual linear geometry
U(r)=h(r/a)/r with h(t)=(2−t)^4(t²+8t+10)/160 within support, zero outside. h nonnegative decreasing. More importantly U as function of squared distance is convex: for u(t)=a U(a t)=h(t)/t,
 u''(t)−u'(t)/t = 3 (t²−4)^2(t²+2)/(32 t³)≥0.
Hence F(s)=U(sqrt(s)) convex on s>0 (derivative vanishes continuously to zero at cutoff, so global convex). For axial nuclear neighbors at ±dR, at point whose central distance is r, squared spectator distances are (dR)^2+r²±2dR r cosθ. Their sum of F-values is even convex in cosθ; max on [-1,1] attained at ±1. Thus spectator attraction sum bounded above by U(dR−r)+U(dR+r), not 2U(dR−r). Missing neighbors at endpoints can only reduce attraction, so add fictitious missing partner for lower bound. For r≤5 and a=6, d≥2 distances ≥15>12, only d=1 contributes. For plus neighbor R+r cutoff occurs at r=2 exactly; minus remains in support and positive denominator. Two exact polynomial pieces on t∈[0,2/5] and [2/5,1], multiply positive denominators R−r (and R+r when active), rational Bernstein subdivisions guarantee H1 f/f≥λ=−.31730 everywhere inside. No orientation approximation.
Outside all balls, gradient zero and distance from each nucleus ≥L. For fixed axial z, at most two nuclei have |z−z_j| in each half-open shell [mR,(m+1)R), one on each side. Since U decreasing, total U ≤2[U(L)+U(R)] because supports beyond 2R vanish; this exact outside floor is above λ. Thus entire space covered; spectator pairing no permanent electron assignment.

## 5. Exact finite transfer
Every nuclear distance is dR; residual nuclear sum Σ_{d=1}^{N−1}(N−d)U(dR) exact (only nearest survive here), constant −Nv0. Total lower ≥Nλ−Nv0+(N−1)U(R), outward floor 1e−12 total. Exact independent replay rederives ball convolution from radial overlap probability, h and convexity identities, alternate local polynomial from (w−h)/r, exact Bernstein coefficients via integer binomial expansion, outer bound, actual source SHA/metadata and all pair counts. Source-specific nuclear sums retained. 
   
Negative numerical screens shell vs ball, weaker bound twice nearest attraction, all a values retained as proposals. Direct H2 Hall–Post failure saved as exact bound on a particular bad decomposition, not accepted lower. 
From clean extraction: sha256sum -c SHA256SUMS; python replay.py (Python standard library + SymPy); this lower replay requires no upper assets or SciPy/NumPy. 
