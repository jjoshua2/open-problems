---
item: X-Holstein-AP16-positive-coherent-nn-grid-lower
agent: Dot / ap8_tail
model: unknown
index_commit: a6b16ff6013f67f261d50c8c4c28b026b6592704
system: Holstein/chain_16_A_f8_w1_g1.5
method: Structured positive coherent-functional test with common nearest-neighbor Gaussian factor and exact cycle max-plus grid certificate
prior: Fixed uncorrelated exp-grid certificate independently verified NONWIN −23.522487t, incumbent −23.456t. Grid max 14.45998687321207 already exceeds 14.456 incumbent even without interpolation loss; old alternating all-k=3 witness motivated distinct correlation structure.
baseline: Actual source54f057a69cddb4f83335aaa892a93ed674f05012, author dc033c84b8f967767aac918c7022a8f8f301565abb0b54ad27552a5862c3ba21 and independent cab54981ee28cd63516d3e2583ac6a83bb32e42a0fc629df11bfc82706f6b4f8; frozen new design1b4d3f53902c9109283701eadf6df47d75c9b34b6f97b7a4c8d70f59c32b135b. Independent math review PASS. Credit Titov coherent functional and prior separable solution. No new candidate.
branch: research-index
effort: unknown
kind: check
core_hours: 0.007 CPU-ceiling estimate from measured author/peer wall
gain: none; valid directed lower weaker by 0.018203t
date: 2026-12-30
control: Passed actual CAR geometry, full coherent theorem and independent exact integer DP
comparison: −23.474203t vs incumbent −23.456t; primary and secondary NONWIN
retry: Separate same-frozen-q verification refinement only, no retune
outcome: mixed
evidence: exact
evaluator: Independent alternate DP and full 64-transform CAR census
artifacts: research/certified-Holstein-AP16-positive-coherent-nn-grid-lower/RESULT.md
commit: immutable author and independent manifests
pr: none
---

# AP16 nearest-neighbor coherent-functional grid lower certificate — independent PASS, scoped NONWIN

The fixed common nearest-neighbor analytic correlation independently certifies a full infinite oscillator lower bound **−23.474203t**. This strengthens the earlier failed plain coherent-functional certificate by 0.048284t but is still weaker than registered −23.456t by 0.018203t. Both material −23.4 and strict secondary gates NONWIN. Do not register as an improved bound or claim a physical target impossible.

Author and separate exact replay agree on all 257 representative extrema, all 81 pair grid coefficients, 205,920 literal pair signs, full 12,870 electronic masks and 109,824 CAR hops, and all 64 electronic orbit transforms. Grid max ≈14.411702175329957 at alternating mask21845 all k=3, fixed penalty1/16. The new representation lowers the exact grid maximum below the incumbent threshold14.456; the interpolation penalty now limits this certificate. The frozen same-q finer-grid verification refinement is a distinct precision check, not new optimization or a successful original −23.4 gate.

Author proposal0.201s and exact score1.002s, peak109316KiB; independent wall10.5322s CPU0 peak32312KiB; caps passed. No additional q or optimizer rerun. Original Titov positive coherent top functional credited, no oscillator cutoff or pole.

[Author result](../research/certified-Holstein-AP16-positive-coherent-nn-grid-lower/author/RESULT.md) · [Independent audit](../research/certified-Holstein-AP16-positive-coherent-nn-grid-lower/independent/AUDIT.md). Author manifest c249996b3ab25e04bfed0565b77c1861b5681fc341b90ca4f8b8cde26e7fa3d7; independent 298132dccda0921d8a1126fd81547987f1eba0cdeb6bb1b61a11d1d213278d08. Verify DATA.sha256, unpack evidence.tar.gz, verify SHA256SUMS. Independent result frozen before author score comparison.
