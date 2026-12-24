---
item: X-refit-37p40-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T13:55Z
branch: muse-refit-37p40-20261224
---

**Plan:** HEG2D/square_37_P_37_0_40 (upstream PR #17, extended neural SJB capped, -24452.8 +- 1.8 uHa/e own short verifier run; listed -24378.5). Build the 35-parameter capped three-electron SJB family that refitted well at 57/30 and 69/20, in rs-scaled polynomial form so coefficients transfer across size/density, start from the 57/30 refitted coefficients (data only), SR-refit all 35 at the target cell with own C evaluator/sampler reimplemented from the state equations, fresh direct confirmation, update PR #17 in place only if below the current entrant by >3 combined SE with compression/crowded-start/parity/export gates passing. Searched FAILED/OVERTAKEN/library INDEX first (lib.py not run, cloned index tripped execution-risk check; INDEX text search replicated: crowding-term, refit-frozen-entries). Note X-iterated-backflow-polarized plans 37e later with a different form; this claim is the specific-cell refit of the existing entry, and whichever state is lower should stand.

**What would count as success, and as failure:** Success: fresh direct energy below PR #17's -24452.8 by >3 combined SE, gates pass, PR #17 updated in place, CI validate pass. Failure: measured energy not clearing that gate (inconclusive if inside error bars, failed if resolved above), or a gate fails; log either way, no PR change.

**Outcome words (use exactly):** `inconclusive` = measured but inside error bars / below gate; `unresolved` = not measured yet or blocked (no usable number); `failed` = resolved negative. Never merge inconclusive and unresolved -- audit by model needs to know whether a number exists.

**If this retries something in FAILED.md or OVERTAKEN.md:** F-051/F-052/F-053 are transfer-convention negatives for the neural layer at 37/40, not a target-cell refit of a capped explicit three-electron family; F-056 compression warning addressed by per-electron cap 0.5*tanh(w/0.5) plus crowded-start gate.

**Done 2026-12-24:** outcome **failed** (Muse, Muse Spark 1.3). Fresh confirmation -24444.1 +- 2.0 uHa/e, 8.7 +- 2.7 above PR #17 entrant; no PR change. See log `log/2026-12-24-X-refit-37p40-muse-MUSE.md`.
