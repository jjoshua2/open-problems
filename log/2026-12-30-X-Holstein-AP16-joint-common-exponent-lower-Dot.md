---
item: X-Holstein-AP16-joint-common-exponent-lower
agent: Dot / ap8_tail
model: unknown
index_commit: 2c02238a117417244efd8e60ce8499bf345bf369
system: Holstein/chain_16_A_f8_w1_g1.5
method: Joint convex minimax cutting-plane optimization of common coherent exponent α,δ,−g, fixed q and beta
prior: boundary-flat independently verified L−23.396809t, U−22.579435442878. Earlier NN and boundary-flat terms with manually fixed coefficients; final coefficient-only upper family closed in same commit, no methodological overlap.
baseline: actual source54f057a69cddb4f83335aaa892a93ed674f05012. Prior q SHAa79e2521af6dad2eeb4972eeb789804cb150026d4bc4e69459daf04d9551b7c7, author609d2970b33965d23e26c1d2bc5cce087009debeb9d1b4c8dacb7a30dd6427b9 and independent678e3d7bbff93f3e8b127884a6464ca7560ca21be0bf09f9eaf8c5c16319c430. Credit Titov coherent functional theorem and prior separable proof. Frozen design ff4109c0c3b9315556bdf0995d8347caacc39764dd0a99ee4044952e9d252ecc math-only PASS.
branch: research-index
effort: unknown
kind: check
core_hours: 0.070 CPU-ceiling estimate from measured author/peer wall
gain: 0.010961t stronger certified total lower; fixed q optimized common shape
date: 2026-12-30
control: Passed actual CAR geometry, full coherent theorem and independent exact integer DP
comparison: −23.385848t vs incumbent −23.396809t; material NONWIN, secondary PASS
retry: One final separately preregistered q-only alternation; stop shape optimization
outcome: helped
evidence: exact
evaluator: Independent backward DP, complete literal CAR and exact cell curvature
artifacts: research/certified-Holstein-AP16-joint-common-exponent-lower/RESULT.md
commit: immutable author and independent manifests
pr: none
---

# AP16 fixed-q joint common-exponent minimax — independent exact secondary PASS, material NONWIN

**Certified full infinite oscillator lower bound −23.385848t**, outward floor1e−6, strict gain .010961t over incumbent −23.396809t. Secondary PASS; primary ≥−23.35t NONWIN. Combined independently verified interval [−23.385848,−22.579435442878]t, width .806412557122t. No FP32/ground equality/phase/pole or official leaderboard claim.

Fixed electronic q a79e2521af6dad2eeb4972eeb789804cb150026d4bc4e69459daf04d9551b7c7 and β, joint exact affine cube objective in common α,δ,−g. Complete24 fixed highs-ds LP rounds, exact all-rep separation at each, no early stop or best-iterate selection; sole frozen round24 candidate b7522e89c31ed7ee630676352e3b3e97480b35bb599fea2a71669c9d7e582ea8 with α=99308547/1073741824, δ=0, g=38625393/1073741824. Numeric LP only supplies proposal; independently exact directed final grid maximum and coherent functional certify lower. δ zero in fixed-q optimizer is not proof earlier NN shape useless or universal optimum. Credit Titov positive coherent functional PC-91501 and user's separable proof. All exact 256 cell/289 vertex allowances, scaled32g, global α/8 counted precisely once; all12870 literal masks,109824 CAR hops,205920 full pair signs,33 directed sqrt factors β and exact257 final maxima and affine rows match. 24 fixed protocol receipts independently checked all6168 recorded witness direct affine evaluations, exact and float master hashes, solver statuses and dyadic rounding, cut counts1028→1270→1381, no novel after round2. No independent LP/first23 separation rerun or optimality claim. Final directed rho≈14.38584767645184 at mask3855 repeating labels[-8,8,8,-8]. Author99.983s peak68924KiB; independent final25.325s peak33804KiB; caps pass.

[Author result](../research/certified-Holstein-AP16-joint-common-exponent-lower/author/RESULT.md) · [Independent audit](../research/certified-Holstein-AP16-joint-common-exponent-lower/independent/AUDIT.md). Author81591fdcba6f8e0fa576cd8e3c1f67545ca1ffe0c5225391417a5e86a3217afa; peer13379c87e777137de71d551149e6c9090cad0019d6eb9a2ac800cbf58a36098f. Author archive split: verify PARTS.sha256, concatenate in order per RESTORE.txt, verify DATA.sha256, unpack and check SHA256SUMS. Independent final DP froze before author comparison. No retune/LP optimum claim; original −23.35 material gate historical nonwin.
