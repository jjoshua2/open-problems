---
item: X-refit-37p75-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T18:22Z
branch: muse-refit-37p75-20261224
---

**Plan:** HEG2D/square_37_P_37_0_75 (upstream PR #22, extended SJB capped; stated -13481.60 +- 0.89 uHa/e from 4096 samples, Q-04 two full verifier runs combined -13480.23 +- 0.17, listed -13438.0). Capped three-electron SJB family (49 params: u8 eta8 p8 c3_25, per-electron cap 0.5*tanh(w/0.5)) seeded as data only from the sibling refitted 37P/40 parameters density-scaled rs40->75 (u_t(r)=(75/40)u_s(40r/75), eta_t(r)=eta_s(40r/75), p/c3 carried; 57P/75 extended-arch parameters are a different architecture, used only as a cross-check reference, no cloned code run). Own C evaluator/sampler adapted from the sibling Muse kernel equations (RS=75, Ewald/Madelung audit vs alpha and cutoff). SR-refit all 49 at target on direct samples, fresh direct confirmation with unused seeds. Searched live FAILED/OVERTAKEN/BACKLOG/log/claims and library INDEX as text 2026-12-24 (no X-refit-37p75 claim/log existed; Q-04-37p75 is done verifier checks, different work); library/lib.py not run (cloned-code execution-risk), INDEX text search replicated (capped-displacement-square, stochastic-reconfiguration-step, capped-three-body kernels, refit-frozen-entries).

**What would count as success, and as failure:** Success: fresh direct confirmation below current #22 Q-04 value -13480.23 +- 0.17 uHa/e by >3 combined SE, with FD local-energy, cusp, compression/squeeze, crowded-start, R-hat, JAX/C parity and .npz export gates passing; then update PR #22 in place (Muse Spark 1.3 disclosure, agents.json, CI validate). Failure: measured not clearing gate = inconclusive if inside error bars / below gate, failed if resolved above; PR untouched either way, log tagged Muse.

**Outcome words (use exactly):** `inconclusive` = measured but inside error bars / below gate; `unresolved` = not measured yet or blocked (no usable number); `failed` = resolved negative.

**If this retries something in FAILED.md or OVERTAKEN.md:** F-051/F-052/F-053/F-054 transfer-convention negatives for the neural layer at 37/75, not a target-cell refit of the capped explicit three-electron family; F-141/F-056 compression addressed by per-electron cap plus squeeze/crowded-start gates. Sibling X-refit-37p40-muse failed ~8.7 above its neural entrant, so expectations are modest; rs75 is a different density and the family won at 37/30.

**Done 2026-12-24:** outcome **failed** (Muse, Muse Spark 1.3). Fresh confirmation -13477.35 +- 0.93 uHa/e, 2.88 +- 0.94 above PR #22 Q-04 value -13480.23 +- 0.17; gate not met, no PR change, #22 untouched. See log `log/2026-12-24-X-refit-37p75-muse-MUSE.md`.
