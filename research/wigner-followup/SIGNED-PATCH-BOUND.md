# Signed near-shell patch Hessian bound with explicit boundary/defect penalty — independent analytic lemma

Source-only follow-up to exact signed nearest-shell lattice result 36cd2956001293233df610fd41730db0d7e29934ec38fdd462a5a0a8c915f049 and independently verified angular quartic 2596c0d4..., RIGIDITY Git3d213c83... at ba4097d5, FORCE Gite0ee9e7c... at b76b0f469, arbitrary-subset linear-tail lemma e7597fe8.... No catalogue or target evaluation. Conditional on the same sharp Gaussian comparison and RIGIDITY regularity theorem. This proves a signed shell patch inequality and explicit linear defect penalty, NOT a new full continuum energy certificate or finite coefficient.

## 1. Exact graph development at finite radius

Use density-one triangular spacing a, 0<ε≤10^-3, shell graph on the periodic lift with an undirected edge for every distance in [a(1−ε),a(1+ε)]. A regular vertex has exactly six such neighbors (by RIGIDITY, which uses an open interval and all others >√2a; our closed interval adds none at regular sites). All other labels/lifts may have arbitrary degree. Count images; own translations may be included in the graph, with periodic displacement difference zero, so they change no Hessian quadratic form.

Fix integer R≥1, L=4R+2 and choose ε satisfying

100 L ε < π/6,    2 ε[L+50L(L+1)] < 1−ε.

A root whose graph ball of radius l≤L consists entirely of regular points develops its graph ball to exact abstract triangular lattice vertices of distance≤l, with internal edges verified below if one-layer regular extension is present. At every intermediate vertex of depth<l all six neighbors are regular, so RIGIDITY §4 gives cyclic direction gaps in [π/3−4ε,π/3+20ε]. Choose root frame from one nearest edge. Relative to any incoming reverse edge, cyclic outgoing directions differ from their six ideal angular increments by at most 5×20ε=100ε; hence after k steps the actual direction of an outgoing edge differs from its nearest global-frame ideal direction by ≤100kε. This follows by induction including the root (initial reference exact), and uniqueness holds by the first displayed bound. The six directions at every intermediate vertex match all six distinct ideal directions: relative order/incoming edge construction maps each to its cyclic increment and global closest direction is unique within π/6.

Assign to any path of n≤l shell steps the integer triangular label obtained by summing those ideal nearest vectors. Endpoint position differs from root plus that lattice vector by at most

a ε[n+50n(n+1)] ≤ a ε[L+50L(L+1)] = a E_L,

since per step length error≤aε and angular chord error≤100kε a. Two paths to the same endpoint cannot give different labels, which are separated by a, because 2E_L<1. Two distinct regular physical endpoints cannot give the same label, since their separation≥a(1−ε)>2aE_L. Conversely any ideal word of length≤l can be lifted by choosing its unique actual outgoing direction, producing an actual endpoint in the graph ball. Thus the actual ball of radius l is bijective with the exact triangular lattice ball. For edges among vertices of radius l−1, extend a chosen path by one edge (length≤l) and apply consistency; conversely each nearest ideal edge with endpoints in ball l−1 is realized by the same extension/path injection. This verifies internal edges of l−1; additional edges between outermost vertices need not be asserted without the one-layer extension. The periodic lift is crucial: actual positions, even repeated labels in distinct translations, are treated as distinct vertices. The displacement field itself is periodic. No shortest period restriction required for this local development and translation-orbit count.

## 2. Signed patch form and boundary

Let p0=a^-3. For each shell edge e=(i,j), H_e=r^-3(3u_eu_e^T−I), P_e=2r^-3 u_eu_e^T. For a periodic vector displacement b_i write h_e=(b_i−b_j)^T H_e(b_i−b_j), and p_e=(b_i−b_j)^T P_e(b_i−b_j)≥h_e nonnegative. The exact signed nearest-shell ideal-lattice bound 10p0 Σ|b_i|² is the previous sharp algebraic lemma, not the 12p0 positive form. For a developed B_R patch (all sites regular out to R+1), extend displacements by zero outside the finite ideal ball. One can use a sufficiently large compatible ideal periodic lattice padded by zeros to apply the 10p0 bound exactly; no interaction with padding boundaries. The full ideal shell form equals internal ideal edge form plus missing boundary-edge contributions b_i^T H_e^ideal b_i. Since H_e^ideal≥−p0 I, subtracting these costs at most p0 times missing degree times |b_i|². Thus ideal internal form≤p0[10 Σ_patch |b|² +Σ_patch d_missing(i)|b_i|²].

Actual shell Hessian versus ideal edge: ||H−H^ideal|| ≤p0 Δ, Δ=6ε/(1−ε)^4+300 L ε. Use mean value |(r/a)^−3−1|≤3ε/(1−ε)^4, ||3uu^T−I||=2, and ||uu^T−vv^T||=|sin angle|≤100Lε for unit ideal direction v from developed frame. The actual-to-ideal internal edge form error≤p0 Δ Σ_edges|b_i−b_j|²≤12p0 Δ Σ_patch|b|², because internal degree≤6. No sign assumption on h_e. Therefore every such actual patch satisfies

Σ_internal actual h_e ≤ p0[(10+12Δ)Σ_patch |b_i|² + Σ_patch d_missing(i)|b_i|²].  (P1)

## 3. Average over graph patches, keep missing-edge penalty positive

Let G be roots with graph ball radius3R+1 entirely regular. For each G center take developed patch B_R. Let F be roots with a nonregular point within graph radius4R+1; call others deep-good. M=1+3R(R+1) ideal ball cardinality; J=M−(2R+1)=3R²+R intersection cardinality of two balls at adjacent centers. In axial coordinates B_R={max(|m|,|n|,|m+n|)≤R}, B_R outside translate by (1,0) is the union of two boundary strips m=−R or m+n=−R, each R+1 vertices intersecting in one. Boundary missing degree sum is 12R+6: 6 corners missing3 directions, 6(R−1) side vertices missing2 each, all interior zero. These identities also hold R=1.

Sum (P1) over one period of G centers, counting actual lifts in every patch. Translation-invariant incidence counting makes each vertex/edge orbit coefficient the number of translated center lifts whose patch contains that vertex/edge. If i belongs to any G patch, all points within graph distance2R+1 of i regular (triangle inequality in graph distance). Develop its local ball; possible centers whose patches contain i are a subset of exact M candidates. The sum of their missing-degree coefficients at i is at most 12R+6 because each ideal relative center in B_R(i) contributes the corresponding ideal boundary deficit (include all centers to upper-bound nonnegative deficits). Thus the summed RHS ≤p0[(10+12Δ)M+12R+6] Σ_period |b_i|². For each shell edge e, multiplicity w_e≤J: if no G patch contains it this is immediate; otherwise both endpoints lie in a locally developed ball of radius2R+1 rooted at an endpoint, and centers containing both lie in the ideal intersection. If either endpoint is deep-good, every one of its J candidate centers within R has all sites within 3R+1 regular (≤4R+1 from that endpoint), so w_e=J. The candidate intersection around the endpoint is verified by developing through R+1 (paths from the adjacent endpoint of length≤R fit inside R+1). All needed local radii≤L; no cycle inconsistency by section1.

Exactly J Σ_shell h_e =Σ_Gpatch Σ_internal h_e+Σ_shell(J−w_e)h_e. Coefficients J−w_e nonnegative, vanish if either endpoint deep-good. Thus for all periodic displacements,

Σ_shell h_e ≤ p0 c_R,ε Σ_i |b_i|² + Σ_{shell edges incident to F} p_e,
c_R,ε = [(10+12Δ)M+12R+6]/J.  (P2)

Here we bound only missing signed contributions by positive P, never assert that an arbitrary whole shell graph has the ideal signed bound. Own-image edges of equal displacement have h_e=p_e=0, so periodic orbit multiplicities cause no physical issue. Strict example independent of target: R=6,L=26, ε=10^-7 gives E_L<.004, 100Lε<.001, Δ<.001, M=127,J=114, missing degree78; c_R,ε <[(10.012)127+78]/114<12. No optimization or finite catalogue arithmetic. The limit in ideal graph coefficient at fixed Δ→0 and R→∞ is10.

## 4. Explicit linear D bound on defect edges despite unbounded bad degree

Use existing RIGIDITY regular-failure bound fraction≤K_ε D. A root in F is either nonregular or has a shortest graph path of length≤4R+1 to its first nonregular point. Reverse this path: at a nonregular point at most9 regular shell neighbors counting lifts by RIGIDITY §4 (disjoint near-neighbor disks; ratio<10), then each regular point has 6 shell neighbors. Thus

p_F=|F|/N≤K_F D, K_F=[1+9 Σ_{j=0}^{4R} 6^j]K_ε.

No regularity or degree bound for the nonregular-neighbor graph itself. Let d_i be shell degree including all lifts, s_max=(1+ε)². For t∈[1,2], y_i(t)≥e^(−2s_max)d_i. Integrate over this unit interval and sum on F. The independently proved weighted arbitrary-subset lemma with f=1_[1,2] gives α=3 C√2, β²≤2 C(1+M0)√2, M0=4+2√π, C=2a√π; here packing bound m(t)≤M0 on [1,2]. Hence

(1/N)Σ_{i∈F} d_i ≤ e^(2s_max)[p_F M0+αD+β√(p_F D)] ≤ K_deg D,
K_deg=e^(2s_max)[K_F M0+α+β√K_F].

This avoids counting unbounded bad vertex degree merely by bad vertex count. Each unordered shell edge incident to F counted at least once in Σ_F d_i (translation orbit incidence). If |b_i|≤Bmax uniformly, p_e≤2pmax|b_i−b_j|²≤8pmax Bmax², pmax=p0/(1−ε)^3. Therefore explicit defect penalty

(1/N)Σ_{shell edges incident to F} p_e ≤ 8 pmax Bmax² K_deg D.  (P3)

In a bounded force field Bmax=R_f H'^(-1/3) from earlier source. For arbitrary unbounded displacement, keep exact weighted positive defect term in (P2); cannot convert via count alone. Pointwise D≥0 and all bounds apply also after state expectation by integration.

## 5. Exact scope and tail
For full ordinary Hessian quadratic form, add every off-shell physical edge using ONLY the positive bound h_e≤p_e; hence

(1/N)Σ_all physical h_e ≤ p0 c_R,ε overline|b|² + 8 pmax Bmax² K_deg D + (1/N)Σ_offshell p_e.

Optionally last term≤2 overline[b_i^T P_offshell,i b_i] by ordinary pair square inequality; no signed-tail assertion. Own images/self fixed and background derivatives as FORCE, absolutely convergent Hessians. Thus near-shell tangential cancellation transfers rigorously to arbitrary finite periodic configurations with explicit boundary and linear bad-degree penalty for bounded fields. This is not yet an improvement of the complete aggregate energy bound: off-shell positive tail, enormous K_ε and K_F, force descent metric and finite-path perturbations still matter. In particular (P3) error enters descent proportional to D with a potentially huge coefficient; an actual finite certificate cannot set it to zero. Need separate mathematically reviewed combination, possibly weight-level localization that avoids global worst-case K_ε, before considering fixed coefficient materiality. No finite target, phase, long-range crystallization, or publication claim. 
