# Fixed weighted seven-window pair-block Schur lower — design only

Design snapshot research-index 36e7212423af287b0462ca6a3fc2e6a0540ca8f1, actual audit ebd6c895356a1179842cf1104d29ad7795dd13e04b2b72016d03eec5d8b1c578. No candidate, new counts, numerical solve, spectral target evaluation or public edit executed. Requires separate successful prospective claim and clean overlap audit before execution.

## Frozen physical target and inputs

Actual AP16 Holstein/chain_16_A_f8_w1_g1.5, fixed8 spinless, t=ω=1,g=3/2, signed antiperiodic, official JSON blob 54f057a69cddb4f83335aaa892a93ed674f05012. Incumbent independently verified lower −23.456t and latest independently verified upper −22.554910313674t. Existing six-window weighted proof original archive f71bd5437600f4d5942645ef0f7fafd6b96d960e/research/certified-holstein-tdl-adaptive-six-site/adaptive_lower.tar.gz.part00/01/02 joined SHA256 42486f2825cae1a38f1984d2d12b2e7eb9705b6851b45c3f35458a8feb2a3d0e; independent archive SHA256 0125f8ebe56b11fa95acd75af443f9d5a544efdd604b020b14fb76afb485f449. Prior six-site shifted K local λ=−341/1000, W6=(12,17,21,21,17,12)/100, T6=(10,23,34,23,10)/100. Prior seven-window *diagonal* Q preflight capacity nonwin, frozen manifest 10a7dd57ca637bf1dfc868e6972ae3fcd2bfff56cca6c29b226f7aa72d330851: n1 P41944, n2 P1331013, n3 proven >1500000 at θ3=0, no λ numerical evaluation.

Fixed seven-window shifted K7=(K6_left+K6_right)/2, onsite W=(12,29,38,42,38,29,12)/200, bonds T=(10,33,57,57,33,10)/200. Both exact sum1, open length7, all weights strictly positive. This convex combination inherits only incumbent λ−.341; prospective sole target λ=−334/1000 is not guaranteed true. If all required sectors and finite transfer pass, L_AP16=16 λ−(9/4)8=−23.344t, strict gain .112t (material gate ≥.10). No other λ, weights, thresholds, occupancy cutoffs, matching policy or witness retry.

Fixed positive-row tail model from archived proof: c=g=3/2; R=70; oscillator weight z(r+1)/z(r)=c/√(r+1) if r+1≤c², otherwise1. Fixed θ(n1)=θ(n2)=3/10, θ(n3)=−3/20. Small weighted electron hopping matrix per n1,2,3: one symmetric ground eigenvector proposal, φ_e=nearest ties-to-even abs(eigenvector)*10^10, assert positive; exact rational τ_e thereafter. No φ tuning. Numeric proposal irrelevant to proof correctness.

## Exact census and complete P/Q decomposition

For each n=1,2,3 and each electron mask e, build exact local score f_j(r,n) and τ_e as archived, with upper sqrt intervals at 10^10. Define P as every state within r_i≤70 whose exact rational row lower h(e,r)≤θ. Prove for each mode/electron mask that all r>70 safely excluded via monotone Young-bound and sum of other mode minima. Thus every Q outside finite P has h>θ, including infinite and disconnected Q.

Exact adaptive membership DP first. For each sector P≤1,500,000 required, abort if saturated exact recurrence proves excess; no full candidate/alternate on failure. If P passes, enumerate P keys and every literal electron/phonon neighbour. Count Qc exactly = distinct Q states adjacent to P by a nonzero matrix element. Qc≤4,000,000 required. Complete directed P-P and P-Q edge counts and compact-memory estimate before matrix or CG. Any partner outside Qc MUST NOT be matched or added. Every Q\Qc including infinite disconnected states remains scalar diagonal θ−λ, positive. No Q truncation assumption.

Canonical packed key: electron mask in upper 7 bits, oscillator occupations (0..70) in lower 49 bits via 7-bit fields each. Exact uint64 key comparisons no collision alias. Fixed CAR open-order hopping sign and oscillator signs as archived (b→−b), Qc includes both electron and phonon P edges.

Resource preflight: compact key/index tables load≤.5; capP=nextPow2(2P), capQ=nextPow2(2Qc). Conservative estimate
12*(capP+capQ)+8*(P+Qc)+12*(E_PP+2E_PQ)+8*(P+Qc+2)+128*(P+Qc)+512 MiB
where E_PP directed and E_PQ directed P→Qc from exact census. Verify against 3.5 GiB before allocation. If implementation requires larger buffers, include them, not omit. Cumulative 2CPU/30min/3.5GiB measured RSS/time guard; abort cap failure. P/Q cap includes every actual state retained; no alternative matching outside Qc.

## Exact Q-pair construction (the sole method change)

For Qc state i=(e,r), positive weight χ_i=φ_e∏z(r_j). Original full weighted row lower h_i; negative edges weighted by ratio. Let
D_i = h_i − λ + Σ_{p∈P adjacent i} lower(|H_ip| χ_p/χ_i).
This is conservative exact rational (h_i uses outward upper sqrt contributions; missing P contributions use outward lower sqrt/ratio). Since i∈Q, h_i>θ, hence D_i>θ−λ>0. Compute per-electron integer LCM denominators and numerator tables as archived to avoid floating Q lower. For Q outside Qc use d=θ−λ as scalar; no edges to P.

The standard weighted edge inequality on every Q-Q edge yields Q(H−λ)Q ≥ diag(D_i) on Qc and θ−λ elsewhere. Restore a fixed collection of disjoint *electron-hop* edges entirely inside Qc. Such edges have equal oscillator tuple, exact magnitude a=T_j>0, and exact weight ratio r=χ_b/χ_a=φ_b/φ_a (rational, no sqrt). For every eligible edge (i,j), construct deterministic matching by order:
1. descending exact rational T_bond (distinct values 57/200,33/200,10/200);
2. ascending min canonical packed key;
3. ascending max canonical packed key.
Choose if both endpoints unmatched. Implementation: for each distinct T descending, traverse Qc keys ascending, enumerate legal same-oscillator Qc electron hops with larger key sorted ascending, choose when both free. No matching outside Qc; no phonon edge matching; no target-dependent weights. Hash complete sorted pair-key records and report matching counts by T.

For a matched edge between i and j, replace the original weighted scalar edge inequality by its exact matrix. Restored correction is
L_pair=a [[r,−1],[−1,1/r]] ≥0.
The bound is full block operator Q(H−λ)Q ≥ Dblock, with each matched pair block
C=[[D_i+a r,−a],[−a,D_j+a/r]],
others scalar D_i (Qc unmatched) or θ−λ (Q\Qc).
All other Q-Q edges, including all between pairs, across Qc and infinite Q, and all phonon edges, are still controlled by original archived weighted row inequality. Restoration adds exact positive weighted Laplacian to diagonal lower; Qblock stronger than original diagonal bound.

C det=D_i D_j+a(D_i/r+D_j r)>0 and inverse exactly
C^{-1}=1/det [[D_j+a/r,a],[a,D_i+a r]],
entrywise nonnegative exact rational. Scalar inverse 1/D_i. Since Dblock≥diag(θ−λ)>0, full square completion applies. Compute exact inverse coefficients and upward entrywise ceilings at scale S=10^12 (independent replay 10^14); this is a rowwise upper bound on inverse elements, NOT a Loewner claim for the ceiled matrix. Each exact inverse entry bounded by 1/(θ−λ), scaled integer fits signed64 under explicit guard.

## Fixed witness proposal and exact certificate

B=P H Qc (all literal signed electron/phonon crossings, nonpositive). Since Q(H−λ)Q≥Dblock, sufficient A=P(H−λ)P−B Dblock^{-1} B†≥0. A symmetric with nonpositive offdiag (inverse entrywise nonnegative). Use compact sparse P-P and P-Q adjacency, matrix-free A action and rational Dblock inverse represented numerically only for proposal. One fixed CG solve A x=1, initial x=0, diagonal preconditioner from exact comparator rounded to float (require positive finite diagonal), rtol1e−10,maxiter5000. If nonconvergent, nonpositive component or guard fails, stop fixed candidate; no eigenvalue target scan or alternate solver. Round q_i=nearest ties-to-even x_i*1e6 once, require positive signed64 integer every entry, hash frozen vector. No eigensolver output is certificate.

Exact row verifier: common L denominator for P diagonal and conservative upper negative-edge magnitudes b_int=L·|B|_upper. Base residual R_i=(exact P diag·L)q_i−Σ_{P-P} upper(|H_ij|·L) q_j. Compute s_j=Σ_{i∈P} b_int(i,j) q_i exact GMP over every P-Q edge. For scalar Qc z_i=ceil(S/D_i)s_i; for pair (i,j), z_i=CinvUpper_ii s_i+CinvUpper_ij s_j and z_j likewise. Exact conservative final row residual
R_i·L·S − Σ_{j∈Qc} b_int(i,j) z_j >0.
All products/sums GMP (or independently proved integer width); no floating premise. Positive-vector identity for symmetric stoquastic A yields A≥0, hence H≥λ on full infinite oscillator form domain by block square completion and finite-support core density. Independent replay with independent Q pair enumeration, per-electron P DP, exact block determinants/inverse rational ceilings and every P/Q crossing; higher 10^14 ceiling scale for independent arithmetic allowed as already prescribed, same frozen q/target.

## Finite AP16 transfer and gate

All n=1,2,3 shifted local sectors must pass; PH complements4,5,6 via staggered fermion particle-hole and b→−b−g exact weighted shift, n0,7 nonnegative (empty/fully occupied displaced oscillators). All local charges covered. Translate all16 weighted open length7 windows cyclically; sum W and T each1, hence SUM windows not divide7. Gauge local AP seam via η0=1,η_{j+1}=η_j s_edge; open windows no loop, local even CAR factor spectator identity, full oscillator spectator identity/form core. Exact finite signed coverage and fixed N8 yields
H_AP16 ≥16 λ−g² N=−23.344t.
Material gate exact strict improvement .112t vs L−23.456, U unchanged. If any capacity, witness, exact row, full tail, source, sign or transfer premise fails, no new lower; retain failure as capacity/proof nonwin, not proof target false. Prior diagonal-Q capacity nonwin remains separate. No new TDL claim, phase, equality, official score or external edits.

Estimated conditional cost: P/Q census exact seconds/minutes, sparse compact Schur CG+exact proof 15–30min if capacities fit; memory 2–3.5GiB based on measured edges and arrays, no assumption of feasibility. Stop at actual cap/guard with preserved receipts. Independent separate replay mandatory before archive. No candidate evaluated in this design.
