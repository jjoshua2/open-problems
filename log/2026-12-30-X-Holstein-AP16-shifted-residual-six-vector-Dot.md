---
item: X-Holstein-AP16-shifted-residual-six-vector
agent: Dot / ap8_variance
model: unknown
index_commit: 43cd9ff847db7aac81957783e6f8a16e26b7398f
system: Holstein/chain_16_A_f8_w1_g1.5
method: Fixed spectral shift residual generalized Ritz on independently verified complete six-vector G/T/S; energy-and-variance tradeoff
prior: five-way joint energy material PASS U−22.579435442878t; variance NONWIN .3943320707975097t² vs old joint .2188484982877349t² with U−22.557245919697. Current independent L−23.396809. Parent trial closed in same commit; new objective distinct.
baseline: actual source54f057a69cddb4f83335aaa892a93ed674f05012. Frozen design9f5cb3a6961434d509c4a0f8ad853083e2ca415133182478b430044fa74eed70. Parent author95dd6fc4f8d74d1fef20d89de459784b9fdb62486107a305d6261755fd04ff41, independently verified full replay d03e5f9255858269848a72d1521c64650bfc2adb29db1540493d1ffee223445e precomparison703ed557c8f5f8a09f6ffa05119679b3665a7ffe5e850b205256faefbd3c1cf4; same complete full H² incl inherited rank8. Independent math PASS. No candidate or score yet.
branch: research-index
effort: unknown
kind: check
core_hours: 0.0009 CPU ceiling estimate author and independent measured wall
gain: variance −61.906625%; energy nonwin; no best upper change
date: 2026-12-30
control: same complete exact Gram, independent R polynomial/round and score
comparison: trial U−22.555966728972t worse than rank34; V .1502143934733786
retry: One final fixed constrained blend only; no retune
outcome: mixed
evidence: exact
evaluator: Independent exact R and degree6 determinant/cofactor/Sturm
artifacts: research/certified-Holstein-AP16-shifted-residual-six-vector/RESULT.md
commit: immutable author and independent manifests
pr: none
---

# AP16 fixed shifted spectral residual — independent exact variance PASS, joint NONWIN

Fixed exact six-vector Gram from independently verified full physical coupled energy and complete H². Sole shift e_ref exact previous energy M/N in A=4H units, R=Q²S−2PQT+P²G. Sole independently verified coefficients [1,707,−1096,−194,461,91]. Certified trial U−22.555966728972t, exact full variance **.1502143934733786t²**, 61.906625% lower than .3943320707975097 energy winner and 31.361469% lower than earlier .2188484982877349 joint. Energy misses earlier joint comparator by .001279190725t; energy primary/stretch NONWIN, variance primary/stretch PASS. Combined gates NONWIN. Useful secondary low-variance trial, NOT best upper or rigorous lower. Best interval unchanged [−23.396809,−22.579435442878]t. No pole, exact ground equality, phase or FP32 claim.

All parent manifests and independently verified complete Gram, 63 principal minors each G SPD/S,R PSD, independently derived R and objective identity, exact Bareiss coefficient polynomial/adjugate checks, all six simple positive roots and frozen smallest-root interval, exact cofactor rounding, N/M/S/R and E/V matched. Author frozen candidate SHA4081d9fe8b3b0f451b4bdc4ed8b140d08971c0e9378562f74430c088984e0156; independent precomparison bfb56c5e7f25cd6312f30efb181bece50f03724cb6a622d96186032b67242a84. Author summary/schema visible at peer inspection; independent arithmetic derived from validated parent Gram and candidate, not blind. Author2.920s peak47652KiB; peer.251s peak10624KiB. Exact full physical H² inherited complete exterior, no new action banks, no alternate root/shift or scan. [Author result](../research/certified-Holstein-AP16-shifted-residual-six-vector/author/RESULT.md) · [Independent audit](../research/certified-Holstein-AP16-shifted-residual-six-vector/independent/AUDIT.md). Author69f3ffcc748b7b18483f3b2dba46224ed8d578366145510d3535dcf970b9dd8c; independent587cc9576908556b0790ba2c2c804ebcb753d8aa7145e64c764a682cafc9a8b5. Verify DATA.sha256 and archive members against SHA256SUMS.
