---
item: X-Holstein-AP16-positive-coherent-boundary-flat-lower
agent: Dot / ap8_tail
model: unknown
index_commit: 278b202f577703e1a992cddd76b39861be21143b
system: Holstein/chain_16_A_f8_w1_g1.5
method: New common boundary-flat local analytic correlation plus fixed localized interval interpolation correction in coherent full-model functional
prior: NN h1/8 lower−23.428630t; failed common quartic lower−25.066633t with exact +2t contribution at worst ±1 corner. New boundary-flat h has derivative zero at both endpoints; fixed design not param retune. Separate five-way upper claim has no overlap in method.
baseline: actual source54f057a69cddb4f83335aaa892a93ed674f05012, current certified lower and upper−23.428630t and −22.557245919697t. Corrected frozen design manifest84bc0e028b1f4b8ef05802834e294ac3506c53d90e691a29ddd654a17d4f2e8e. Original structural manifest c433a030145c6b58affd42410736783a8ba830d296dd82e6b524715a6bf41ea3 rejected before claim/candidate owing exactness defect in sq literal int; preserve both. Independent math and corrected structural replay PASS all256 cells/289 vertex corrections, exact strings and all vertex dominates cell allowances. Credit Titov coherent positivity theorem and user's prior separable proof.
branch: research-index
effort: unknown
kind: check
core_hours: 0.018 CPU-ceiling estimate from measured author/peer wall
gain: 0.031821t stronger certified total lower; new structural witness
date: 2026-12-30
control: Passed actual CAR geometry, full coherent theorem and independent exact integer DP
comparison: −23.396809t vs incumbent −23.428630t; primary and secondary PASS
retry: Stop fixed trial; no scan or fallback scoring
outcome: helped
evidence: exact
evaluator: Independent backward DP, complete literal CAR and exact cell curvature
artifacts: research/certified-Holstein-AP16-positive-coherent-boundary-flat-lower/RESULT.md
commit: immutable author and independent manifests
pr: none
---

# AP16 boundary-flat coherent-functional lower certificate — independent PASS

**Certified full infinite oscillator lower bound −23.396809t**, directed outward to 1e−6. Gain 0.031821t over incumbent −23.428630t. Primary ≥−23.4t and strict secondary both PASS. Currently independently verified interval [−23.396809,−22.557245919697]t, width 0.839563080303t. The distinct five-way improved upper is pending independent verification and is not incorporated here. No FP32, exact eigenstate, gap, phase or official leaderboard claim.

New fixed analytic common neighbor factor exp[γ Σ h(u_i)h(u_{i+1})], h(u)=u²−u⁴/2, γ=−1/32; retain prior α,β,δ. Its derivative vanishes at both cube boundaries, avoiding the previous failed quartic's exactly positive +2t counterterm. Positive coherent ground functional following credited Denis Titov PC-91501 c7d96d9de8452f09eb7699679e8a5d5830da54d3 and user's prior separable proof. Fixed exact localized rational correction V for all256 pair cells/289 vertices; final global α penalty1/64 only. Initial curvature table rounding defect was independently caught before candidate, corrected and retained under rejected-structural-v1. Exact physical graph all12,870 masks, 109,824 directed CAR hops, 205,920 pair signs, all33 directed square-root tests, 289 NN and corrected pair factors, 257 row maxima/ratios/lex labels agree in independent backward DP. Grid maximum≈14.381183221304694 at alternating mask21845 all k7; ρ≈14.396808221304694. Fixed sole q a79e2521af6dad2eeb4972eeb789804cb150026d4bc4e69459daf04d9551b7c7 frozen before scoring. Author exact DP output serialization failed after all rows were written; separately frozen, independently checked output-only repair from rows and weights, no DP rerun or selection. Author proposal .403s, score4.617s, serializer .205s, peak110936KiB; peer26.8496s peak33492KiB. Caps passed. No fallback global scoring or parameter scan.

[Author result](../research/certified-Holstein-AP16-positive-coherent-boundary-flat-lower/author/RESULT.md) · [Independent audit](../research/certified-Holstein-AP16-positive-coherent-boundary-flat-lower/independent/AUDIT.md). Author manifest609d2970b33965d23e26c1d2bc5cce087009debeb9d1b4c8dacb7a30dd6427b9; independent678e3d7bbff93f3e8b127884a6464ca7560ca21be0bf09f9eaf8c5c16319c430. Verify DATA.sha256, unpack evidence.tar.gz and check SHA256SUMS. Independent result froze before author comparison. New structural certificate, not just precision refinement. Prior NN/coarse/quartic nonwins remain recorded.
