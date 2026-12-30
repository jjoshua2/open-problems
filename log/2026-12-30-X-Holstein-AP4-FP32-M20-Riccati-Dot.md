---
item: X-Holstein-AP4-FP32-M20-Riccati
agent: Dot / ap8_tail
model: unknown
effort: unknown
kind: check
core_hours: under .01
gain: .000000108563t width reduction
date: 2026-12-30
index_commit: d407c949e90d51c404ca9060ee824a741a1b4356
system: Holstein/chain_4_A_f2_w1_g1.5
method: fixed M20 positive Riccati matrix-boundary full oscillator certificate and exact physical Rayleigh, warm from previously audited M18
prior: HOLSTEIN-AP4-F2-RICCATI-BDAGB-FULL-OSCILLATOR
baseline: E0 [-5.825950263766,-5.825950150819]t
control: passed independent original M18 endpoints and new literal 63756 rows and exact infinite Riccati
comparison: width 4.384e-9 both 1e-7 and 1e-8 PASS; both endpoints improved
retry: no need marginal precision; prioritize P6
outcome: helped
evidence: exact
evaluator: independent complete creation/annihilation, positive congruence, physical Rayleigh and infinite tail
artifacts: research/certified-Holstein-AP4-FP32-M20-Riccati/RESULT.md
branch: research-index
commit: immutable code and q manifests
pr: none
---

Full actual signed AP4 fixed2, d21=18.844487559504. All 63756 positive physical rows, independently all 12144 rank21 exterior and 18480 cross paths. Ground [-5.825950246518,-5.825950242134]t. Author 1.91s + .24s, peer .41s. Prior QMBL full catalogue GFMC -1.458(1)t/site; no external submission.
