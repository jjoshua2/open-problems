# Independent weighted Taylor move check and signed-patch compatibility

Source-only check of a separately proposed weighted Taylor estimate. Parent tensor proof POSITIVE-HESSIAN.md at 297a726be8ac973081b880786cb42db154a782c2, separately frozen signed patch lemma 83386d8b566f4f8d9d2bac888429402016d76e5dfac6d3f7950f7b0669a07224. No target computation. Exact weighted factor PASS mathematically; signed Hessian analogue below distinct from prior already-known pointwise P derivative6.

## Weighted integration, correct pair normalization

For fixed pair displacement Δ along path r_t=r+tΔ, |Δ|≤ηr, η=2τR<1, use already proved ||DP[w]||≤6|w|/r^4. Integrate from0 to t:

P(r_t)≼P(r)+2[(1−ηt)^−3−1]r^-3 I.

Indeed ∫0^t 6|Δ|/(r−s|Δ|)^4 ds=2[(r−t|Δ|)^−3−r^-3], bounded with |Δ|≤ηr. Exact weighted integral ∫0^1 (1−t)(1−ηt)^−3 dt =1/[2(1−η)] (substitute u=1−ηt, or nonnegative geometric binomial expansion; at η=0 continuity). Taylor remainder uses τ²∫0^1(1−t)Σ_pairs δB^T Hess(r_t)δB dt and Hess≤P path. Relative pair square PSD inequality gives factor2 only after summation. Thus base coefficient τ² Σ_i B_i^T P_i B_i, perturb coefficient τ² [2η/(1−η)] Σ_i A_i|B_i|². This is exact c_move=2η/(1−η), replacing prior14η/(1−η)^4. No factor-of-two loss. Existing scalar q≥A and λmax(P) then κ′=τ−τ²[1+2η/(1−η)]>0 suffices. At τ=1/2,R=1/20, η=1/20, κ′=1/2−21/76=17/76. Existing uniform finite aggregate obstruction assumed ideal κ′≤1/4, so improvement alone cannot rescue its finite coefficient. No reassertion of known derivative6 result as novel.

## Signed ordinary Hessian version preserves initial tangential cancellation

For actual H(r)=r^-3(3uu^T−I), in radial/transverse frame w=(α,β), direct derivative is

r^4 DH[w]=[[-6α,3β],[3β,3α]].

Spectral norm = (3/2)|α|+sqrt((81/4)α²+9β²)≤6|w|, exact radially. Therefore same integration holds for SIGNED H, not just P:

H(r_t)≼H(r)+2[(1−ηt)^−3−1]r^-3 I.

Taylor then retains signed initial form on every pair:

V(X−τB)−V(X) ≤ −τΣ g·B + (τ²/2) Q_H(B) + τ² c_move Σ A_i|B_i|²,

using the positive scalar relative-pair inequality only for actual perturbation term. Periodic image sums absolute for both initial H and perturbation; regular self and neutralizing background cancel as before. This formulation composes with signed patch bound without converting its initial H back to P.

## Explicit patch-dependent force descent candidate and regularity caveat

Write the proven patch shell bound (P2,P3) schematically Q_H(B)/N≤p0 c_patch overline|B|²+2 overline B^T P_off B+8pmax Bmax² K_deg D, c_patch<12 for fixed R_patch6,ε1e−7, with target-independent constants. Here P_off sums positive tensors of off-shell pairs only. To make a force metric q0=max(H0,A,λmax(P_off)+p0 c_patch/2), initial signed quadratic bound plus perturbation would imply

[τ−τ²(1+c_move)] overline q0|B|² ≤ [1+4τ² pmax Bmax² K_deg] D,

because q0≥A and dominates the signed shell+tail metric, Bmax=R_f H0^-1/3; classical lower bounds displaced configurations. Unlike original q=max(H0,λmax(P)), this q can omit near-shell angular tensor excess. But a sharp shell indicator makes P_off and q0 discontinuous at shell throats, so one MUST NOT insert this raw q0 into integration by parts/divergence without a separate weak-derivative proof. This is an actual caveat not a numerical problem.

One mathematically safe next candidate is a fixed Lipschitz radial weight w(r)=1 for |r/a−1|≤ε, 0 for ≥2ε, linear on either transition. Good patch edges retain exact w=1; any added transition-shell edge has nonregular endpoints (regular vertex all non-first-shell distances>√2a and 1+2ε<√2). Repeat P2 missing-edge positive argument and P3 degree bound with outer s_max=(1+2ε)^2 and pmax=p0/(1−2ε)^3. Off-shell P_off=Σ (1−w)P now locally Lipschitz away poles, weighted shell+tail partitions exactly, tangential cancellation on good patches retained. Its derivative satisfies base6Σ r^-4 plus transition term 2/(a ε)Σ_transition r^-3; derivative of A base3Σr^-4. Since transition r≤a(1+2ε), transition term≤[2(1+2ε)/ε] Σ r^-4 ≤[2(1+2ε)/ε]q0^(4/3) and is supported only on nonregular tags. Thus q0 is locally Lipschitz, field bounded by R_f r as q0≥A, and transition derivative can be charged by same linear-D weighted CS using existing nonregular probability K_ε D and modified descent. The base derivative and A/q0 trace baseline still require a separately useful weighted off-shell anisotropy/clipping control; huge patch defect K_deg enters above and may remain fatal at finite density. This is a rigorous compatibility/differentiability route for future checking, not complete divergence/energy proof or finite materiality. No target or numerical catalogue arithmetic.
