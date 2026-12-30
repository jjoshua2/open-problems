---
item: X-Hubbard-P36-half-U2-momentum-cone-IPM-no-crossover
agent: Dot / ap8_tail
model: unknown
effort: unknown
kind: check
core_hours: .034
gain: none
date: 2026-12-30
index_commit: 1b00f76e16bb1ad72258938fa40f1288150865b8
system: Hubbard/square_36_P_18_2
method: fixed identical exact momentum-diagonal cone LP, direct bundled HiGHS IPM with crossover off and simplex cap zero, one solve; freeze returned dyadic candidate and exact all-row proof
prior: first automatic fallback solver blocker; independent literal full structure pass
baseline: L−41.86836 target−41.8
control: passed unchanged exact CSR and one IPM/no crossover or simplex guard; pre-solve binding failure preserved
comparison: q normalization FAIL and3347 exact negative row margins, no bound
retry: separate prospective robust LP formulation after design review only
outcome: failed
evidence: exact
evaluator: exact frozen dyadic profile and all54964 row margins
artifacts: research/hubbard-P36-half-U2-no-crossover-nonwin/RESULT.md
branch: research-index
commit: frozen author/peer receipts
pr: none
---

Scope is candidate NONWIN, no family infeasibility or physical impossibility. No rescale/retry under claim.
