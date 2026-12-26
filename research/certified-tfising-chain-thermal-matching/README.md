# Finite transverse Ising energy-witness negativity: exact thermal chain transfer and matching theorem

**Scope and attribution.** This is a quantitative application of energy entanglement witnesses (Dowling–Doherty–Bartlett, [PRA 70, 062113](https://doi.org/10.1103/PhysRevA.70.062113)); finite transverse Ising thermal energy-detection thresholds are established in Iglói–Tóth [PR Research 5, 013158 (2023)](https://doi.org/10.1103/PhysRevResearch.5.013158). Negativity follows Vidal–Werner [PRA 65, 032314](https://doi.org/10.1103/PhysRevA.65.032314). No new exact solvability, novelty or phase/Tc claim. The previously independently checked square bond-witness author manifest 64e75cbb9c651287e2dc1eaad221d81e1398e26c and audit fe1dac429744a9660ff052c5e21602d1e0715309 supply the a<=1 identity. Here extend to high field and calculate full finite chain Gibbs internal energy, not a ground-state contour mistaken for thermal states. Reused exact Fraction cosine/sqrt and seven ground enclosures from prior independently audited research/certified-tfising-finite at 6764a7015d850066a5efb7e215ef5a5ba8bbd3c7; chains.py 93bf88089ae03583b97205cbf454cf315a92cfea and chain_bounds.csv de1bd6ca202ff2728a75bb7243281e23e7e8aa2d. All source pin/live raw SHA verified independently of numerical comparisons; the source manifest lists the immutable official blobs. Pauli H=−Σ_edges ZZ−h Σ_i X, exchange J=1, use local Hadamards to rotate to −XX−hZ; all energies total unless divided by n. kB T/J is the dimensionless temperature.

## 1. Uniform local witness with boundary correction

For a>0 let B=−X⊗X−a(Z⊗I+I⊗Z), c=1+a² for a≤1 and c=2a for a≥1. W=cI+B. Let s=(|01⟩−|10⟩)/√2 and q=2 min(1,a)². W=P+Q^Γ with Q=q ss† and P=W−Q^Γ. For a≤1, P=4vv†+2ss†, v=((1−a)|00⟩−(1+a)|11⟩)/2. For a≥1, P's even block is diag(0,4a), its odd block has diagonal 2a−1 and off-diagonal −1 (eigenvalues 2a,2a−2). Thus P,Q≥0 throughout, ||Q||∞=q. For any two-site state, Tr Wρ≥−q N(ρ), where N=Tr negative part of ρ^Γ. No spin-sector or symmetry assumption. This is a bound on mean of individual physical-bond negativities, not merely global entanglement; if symmetry makes all bonds equivalent each has that bound. For arbitrary finite graph max degree z, choose a=h/z, then h−a d_i≥0 and Σ B=H+Σ_i(h−a d_i) Z_i, so ⟨Σ B⟩≤E+a(zn−2b) (b distinct undirected edges). Therefore
N_bar ≥ max(0,−[c+(E+a(zn−2b))/b]/q).
All two-qubit negativity ≤1/2, hence at least ceil(2b N_bar_lower) distinct bonds are entangled without symmetry. At T>0 true canonical full-spin Gibbs U=Tr Hρ; a trial energy upper Et gives U≤Et+nT ln2 by free-energy minimization and S≤n ln2. This fallback is conservative, not a spectral-gap assertion.

## 2. Exact finite full-spin chain Gibbs

All seven actual open or periodic chains use the standard Jordan–Wigner Majoranas a_i=(Π_{j<i} Z_j) X_i, b_i=(Π_{j<i} Z_j) Y_i in rotated axes. Quadratic i a^T T b with T=hI−shift gives one-mode energies −s_j,+s_j, s_j singular values (excitation 2s_j).

Open cases both h=1, no parity restriction. T^T T has diagonal 2 except boundary 1, off-diagonal −1. Test v_i=sin(iθ), i=1..n: v_0=0 and v_{n+1}=v_n gives θ_j=(2j+1)π/(2n+1), j=0..n−1; the n distinct eigenvalues 2−2 cos θ_j exhaust the dimension. Direct U(T)=−Σ s_j tanh(s_j/T). Each singular interval uses exact rational Machin π and cosine Taylor from the prior source; monotonic tanh bracket uses w=e^(−2s/T).

Periodic cases all even n≥4. The spin-parity + sector uses antiperiodic Majorana momenta (2k+1)π/n; the − sector uses periodic momenta 2kπ/n. Orthogonal SVD changes fermion parity by the determinant sign of T: ground vacuum even for h→∞, and sign can only reverse as a singular mode crosses 0. For + sector det T=h^n+1>0; even number of excitations selected. For − sector det T=h^n−1, select odd excitations for h>1 and even excitations for h<1, giving physical odd spin parity. At h=1 exact zero mode renders even and odd restricted traces equal, checked explicitly. Never use unrestricted periodic fermion trace or only the even spin Gibbs sector. Norm s_k=√(h²+1−2h cos θ_k), all modes and multiplicities included.

For each sector iterate two positive partition weights Z_p and excitation-energy numerators X_p (p=0,1), initialized (Z_0,Z_1)=(1,0), X=0. Adding mode s, w=e^(−2s/T):
Z'_p=Z_p+w Z_{1−p}, X'_p=X_p+w(X_{1−p}+2sZ_{1−p}).
These exactly enumerate parity-restricted occupations. Let R≥both sector Σs; multiply selected weights by exp((Σs−R)/T). Numerator for shifted U+R has only positive terms X_p+(R−Σs)Z_p. Sum both physical sector traces and divide by strictly positive partition lower; subtract R. No catastrophic cancellation needed. At h=1 exact zero singular value receives weight 1; no division by s.

All interval operations outward dyadic 2^96; source mode √ brackets use 2^48 with integer isqrt, π Machin alternating and directed cos. Exp for nonnegative x: if x≥128 then 0≤e^(−x)<2^−128≤2^−96 (e>2). Else divide by 2^m to x≤1, exact alternating Taylor through k=34 and first omitted term gives bracket, then square with outward rounding m times. Every interval product uses all four corners and every division positive denominator. No floating elementary function in proof. Both ground-energy anchors and mode sums enclosed; overlap consistency checked. ln2 upper via 20-term atanh(1/3) and geometric tail. Witness sign bisection on T grid 1e−4; finite full Gibbs U(T) nondecreasing since dU/dT=Var(H)/T²≥0. Endpoint strict and next-grid witness nonpositive proven in both directions, so positivity extends down to T=0, while next grid is only a witness nonwin, not actual separability. Literal 4-spin P h=.5/1/2, 4-spin O h=1 and 8-spin P h=.5/2 numerical ED calibration at five temperatures each agrees within 1e−10; diagnostic not proof.

| Actual chain | entropy fallback strict T below | exact full Gibbs witness sufficient through |
|---|---:|---:|
|10 O h1|.018969|.2915|
|10 P h1|.041103|.5033|
|200 O h1|.032714|.4066|
|32 P h.5|.001506|.2912|
|32 P h1|.034265|.4149|
|8 P h.5|.001637|.3636|
|8 P h2|.183612|1.1506|

Exact rational endpoint rows and seven explicit T values (including nonwins) in rows.json. The larger sufficient temperature is not a model superconducting/magnetic transition. Since negativity lower positive for every bond on periodic translation invariant Gibbs, but open chain only mean/count, respect boundary scope. Note h=.5 witness denominators q=.125 produce small but strict ground negativity.

## 3. Portable regular-graph matching variational theorem

Let finite z-regular graph have a perfect matching (z≥1), or take compatible such graphs for a thermodynamic density limit. h>0. Put m=min(1,h/z), w=1−m². Choose local unit vectors u,u_perp with ⟨u|Z|u⟩=m, ⟨u|X|u⟩=√w, opposite diagonal moments in u_perp, ⟨u|X|u_perp⟩=m (real single-spin rotation). On every disjoint matched pair choose the normalized state cosθ |u u⟩+sinθ |u_perp u_perp⟩, all other pairs independent. r=tanθ>0, s=sin2θ=2r/(1+r²), cθ=cos2θ=(1−r²)/(1+r²). Local Z=m cθ, X=√w cθ, matched XX=w+m²s, unmatched XX=w cθ². Therefore exact energy density e_trial=−(w+m²s)/2−(z−1)w cθ²/2−hm cθ. The separable/PPT-bond floor is e_class=−z c/2 with witness a=h/z above and c=1+a² or 2a, respectively; product θ=0 attains it. For any h>0 choose
r=m²/[4((z−1)w+hm)].
D=(z−1)w+hm>0, r≤1/4 since hm≥m². Then
e_class−e_trial=m²s/2−(z−1)w s²/2−hm(1−cθ)
≥ r/(1+r²)[m²−2Dr] = m² r/[2(1+r²)]>0.
Thus all ground-energy density sequences have strictly positive average NN negativity; explicit lower 2(e_class−e_trial)/(z q) where q above. Likewise sufficiently low T via T<(e_class−e_trial)/ln2 (or rigorous rational 0.693148). Works at arbitrary fixed h>0, not h=0 (aligned product ground state counterexample), and not an assertion all individual bonds on unsymmetrized limits. No gap, transition, critical exponent, or entanglement depth claim. This simple analytic result uses matching state and ordinary energy witness, not claimed as literature priority.

High-field arbitrary bounded-degree extension: h≥z, use m=1, any matching size M, unmatched singles |0⟩. All cross-matching X products vanish, trial total E=−h(n−2M)−2Mh cθ−M s, optimum not required. r=1/(4h), strict improvement below −hn by M[s−2h(1−cθ)]>0. Boundary field witness c=2a gives exact energy PPT floor −hn (z max degree). For actual square L=11/12/21 open h=4, serpentine path pairs consecutive disjoint neighboring sites (M=floor(n/2)), literal edge census b=2L(L−1). Ground mean negativity floors .008489,.008489,.008152; strict at T=.04 with .000864,.000927,.000874; T=.05,.10 nonwins preserved. Trial energies only enough for physical certificate, not variational records vs listed full-update/QMC. No periodic boundary assumed. Uniform matching density sufficient for generic compatible infinite limit, no claim that an arbitrary graph has a perfect matching.

## Replay
```
python -B verify.py > replay.json
cmp replay.json rows.json
```
Optional source check takes source JSON array with raw literal bytes from each pin/live official path: `python -B verify.py sources_full.json`. The compact manifest contains exact raw SHA and metadata; no external source fetched by checker. Prior source was not modified. All 10 unique official raw content Git hashes and pin/live equality independently verified at freeze; source log lists actual metadata. Runtime ~8 s one CPU, standard library. No changes to public refs or leaderboard.
