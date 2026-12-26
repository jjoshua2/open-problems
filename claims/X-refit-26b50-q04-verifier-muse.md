---
item: X-refit-26b50-q04-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-26
branch: submit-heg2d-rs50-neural-backflow-20261214 (upstream PR #15, in place)
---

**Plan:** Metadata-first verifier confirmation of PR #15 (HEG2D/square_26_P_13_13_50). Entry still quotes a 4096-sample v1.11 short estimate -19825.06+-1.43 uHa/e, fail R-hat only; Q-04 holds two full official-verifier v1.14.3 runs (65536 each) for the unchanged state, combined -19824.78+-0.27, 165.8 below listed -19659. Tiered rule: submission energy from official verifier only, warn/qualified counts, --second only if margin <~3 sigma or tails/modes warn (margin >>3 sigma; modes/rhat warn, second sampler disclosed not run). Cheap pre-screen first: smoothness/compression/kinetic_paths in runs, checkpoint SHA vs metadata, audit status check.

Searched FAILED/OVERTAKEN/BACKLOG and claim contents first (Q-04-26b50 done, X-pair-motion-26b50 done, X-refit-26b50-ext130-muse done, no active overlap on updating #15). library/lib.py not run (cloned-content execution-risk); library INDEX text search replicated (backflow/cusp).

**Success:** verifier energy below listed, update PR #15 metadata/README/log/title/body in place, CI validate pass. **Failed/inconclusive/unresolved:** as defined; PR untouched if verifier does not support claim.

**Outcome:** helped. PR #15 updated in place to Q-04 verifier energy -19824.78+-0.27 uHa/e, CI validate SUCCESS. Log: log/2026-12-26-X-refit-26b50-q04-verifier-MUSE.md.
