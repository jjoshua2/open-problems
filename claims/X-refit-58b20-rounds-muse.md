---
item: X-refit-58b20-rounds-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T14:30Z
branch: muse-heg2d-refit-58b20-20261224
---

**Plan:** Continue SR refit rounds on HEG2D/square_58_P_29_29_20 (upstream PR #75, entrant -46260.3 +- 8.4 uHa/e own sampling; listed -46125.0). The X-refit-58b20-muse log says rounds were still gaining ~6-13 uHa/e reweighted per round at radius 0.1-0.15 when it stopped after five rounds. Run further rounds with larger banks from the packaged #75 weights (130 params: capped per-electron three-electron term 0.5*tanh(w/0.5), spin plane-wave term, extra three-body widths 0.8/4.5 rs), own C evaluator/sampler from that lane, fresh direct confirmation, update PR #75 in place only if paired/direct gain vs current weights >3 SE with compression/crowded-start/parity/export gates passing. Searched claims/log/FAILED/OVERTAKEN/library INDEX first (refit-frozen-entries, crowding-term; lib.py not run, INDEX text search replicated).

**Success:** fresh gain >3 SE, gates pass, PR #75 updated, CI validate pass. **Inconclusive:** measured gain inside error bars/below gate, PR untouched. **Unresolved:** blocked before sampling. **Failed:** resolved negative only.
