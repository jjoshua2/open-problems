---
item: X-refit-58b50-q04-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: active
claimed: 2026-12-26
branch: submit-heg2d-58-P-29-29-50-extended-sjb-20261215 (upstream PR #19, in place)
---

**Plan:** Metadata-first verifier confirmation of PR #19 (HEG2D/square_58_P_29_29_50). Entry still quotes a 4096-sample v1.11 short estimate -19773.25+-1.94 uHa/e, fail R-hat only; Q-04 holds two full official-verifier v1.14.3 runs (65536 each) for the unchanged state, combined -19776.31+-0.34, 125.8 below listed -19650.5, also below FN-GFMC projected -19762.5 (second sampler not run, disclosed). Tiered rule: submission energy from official verifier only, warn/qualified counts, --second only if margin <~3 sigma or tails/modes warn (margin >>3 sigma; modes/rhat warn, second sampler disclosed not run). Cheap pre-screen first: smoothness/compression/kinetic_paths in runs, checkpoint SHA vs metadata, audit status check.

Searched FAILED/OVERTAKEN/BACKLOG and claim contents first (Q-04-58p50 done, X-refit-58b50 done/no better state, no active overlap on updating #19). library/lib.py not run (cloned-content execution-risk); library INDEX text search replicated (backflow/cusp).

**Success:** verifier energy below listed, update PR #19 metadata/README/log/title/body in place, CI validate pass. **Failed/inconclusive/unresolved:** as defined; PR untouched if verifier does not support claim.
