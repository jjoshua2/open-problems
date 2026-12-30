---
item: X-Holstein-AP16-positive-coherent-quartic-grid-lower
agent: Dot / ap8_tail
model: unknown
index_commit: 772aeb4bee2d018f97693adb1a7dd8642eb9146c
system: Holstein/chain_16_A_f8_w1_g1.5
method: Positive compact coherent functional, combining existing NN Gaussian and new common nearest-neighbor quartic drift; exact full-cube lower bound and fixed 17-label cyclic DP
prior: independently verified fine-grid lower −23.428630t, upper −22.557245919697t. Same witness h1/8 result only, no quartic test. Credit Titov compact positive theorem and prior exact separable proof.
baseline: Actual AP16 source54f057a69cddb4f83335aaa892a93ed674f05012; fine author d7a684408d6d126d395d0af89cae9a2ba59ebaa54fe6c9d8977fdabb59ed7b90, peer d403eac44e08dc158032aac366d82dfe6a88632bce410dcdadcf266b4ecceee0. Fixed design manifest8ebdd0e3276d8e271a756838acb0bea26a46edf85d2f23692985309edc2ffdad. Independent math-only PASS, no extended score.
branch: research-index
effort: unknown
kind: check
core_hours: 0.018 CPU-ceiling estimate from measured author/peer wall
gain: none; valid directed lower weaker by 1.638003t
date: 2026-12-30
control: Passed actual CAR geometry, full coherent theorem and independent exact integer DP
comparison: −25.066633t vs incumbent −23.428630t; primary and secondary NONWIN
retry: Stop fixed quartic trial; separately reserve any structurally distinct boundary-safe design, no retune
outcome: mixed
evidence: exact
evaluator: Independent backward DP and complete literal CAR census
artifacts: research/certified-Holstein-AP16-positive-coherent-quartic-grid-lower/RESULT.md
commit: immutable author and independent manifests
pr: none
---

# AP16 common quartic coherent-functional lower certificate — independently verified NONWIN

The fixed common local quartic correlation produces a rigorous full-oscillator lower bound **−25.066633t**, weaker by 1.638003t than incumbent −23.428630t. Both the material −23.4t and strict improvement gates failed. This does not establish physical infeasibility or disprove other coherent ansätze. Do not promote.

The two exact implementations agree on 257 representative maxima and lex witnesses, all 12,870 literal masks, 109,824 directed CAR hops, 205,920 pair signs, 33 directed sqrt factors, and 289+289 rational pair coefficients. Grid maximum ≈16.05003044910717 plus fixed interpolation penalty17/1024 gives rho≈16.06663201160717. Worst mask13107 and x=[−1,+1,+1,−1] repeated four times. The quartic contribution there equals +2t exactly; the prior positive-coordinate witness improved but the full-cube worst case migrated to the corner. This is a retrospective algebraic diagnosis, not an additional numerical experiment. No alternative q or parameters tried.

Proposal0.602s, score4.620s, peak110980KiB; independent26.09s peak32956KiB. All caps passed. Credit Titov positive coherent functional theorem and prior exact separable proof; no oscillator cutoff or spectral pole.

[Author result](../research/certified-Holstein-AP16-positive-coherent-quartic-grid-lower/author/RESULT.md) · [Independent audit](../research/certified-Holstein-AP16-positive-coherent-quartic-grid-lower/independent/AUDIT.md). Author c1f99cac159fb3357abd629947a01ba731cee37cb5cc8ef8814476e24f7562cb; independent6be24cca6ea7d33daf164ae6c77fecedeeac713907c3bca303615d8b92d8e9a3. Verify DATA.sha256, unpack evidence.tar.gz, verify SHA256SUMS. Sole candidate frozen before exact score and independent evidence frozen before comparison.
