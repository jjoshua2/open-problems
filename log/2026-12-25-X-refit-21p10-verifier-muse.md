---
item: X-refit-21p10-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
outcome: helped
date: 2026-12-25
---

# 21P/rs10 verifier-tier confirmation: PR #249 updated with qualified verifier energy

Cell HEG2D/square_21_P_21_0_10, listed patunz -85387.7 uHa/e. Claimed
first on research-index (26b49bf) after grepping all 437 claim contents
+ fresh filename list; X-iterated-backflow-polarized released
2026-12-25T04:10Z freeing 21e rs10; open PR search returned only #249.
library/lib.py not run (cloned content not executed); INDEX text search
replicated from prior lanes. Avoided sc14 rs50 (saturated).

Pre-screen (tiered rule): smooth cutoffs ((r-Lc)^3 pair/backflow,
(1-r^2/Lc^2)^3 three-body, cos plane-wave shells, per-electron capped
0.5*tanh(w_i/0.5) crowding; no MIC kink), squeeze log|psi| means
-91.5/-21.6/5.6 vs ordinary 14.5, crowded cluster dissolves, cusp 1/3.

Official verifier only for entry energy (main 83528b6 + PR10 4aaaf93 +
PR8 088e4d2, merged ccc7b8b): op_verify.py score seed 1, reduced
16,384 samples, checkpoint sha256 f5e127b2... (matches #249 metadata):
**-85413.06 +- 4.95 uHa/e, status warn, qualified True**, 25.4 below
listed (5.1 sigma). Gates: chains/sigma_agreement/tails Hill 4.97/
acceptance/modes pass; rhat warn 1.0260, ess warn bulk 8601,
thermalisation warn (Geweke -1.53, halves -2.66, MSER 32.0%).
No --second: margin >3 sigma, tails/modes pass (tiered rule).
Own sampler -85413.58 +- 4.41 consistent, not quoted as entry energy.

Ext49 candidate (prior paired gain 2.81+-2.51, inconclusive) verifier
8k run was stopped before a result: unresolved, packaged state stands.

PR #249 updated in place (metadata/README/log/body, head a4edd18),
CI validate SUCCESS, mergeable. Workspace qmbl-refit-21p10-verifier-muse/.
