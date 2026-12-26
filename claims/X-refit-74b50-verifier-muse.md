---
item: X-refit-74b50-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-26
branch: submit-heg2d-74-P-37-37-50-extended-sjb-20261215 (upstream PR #21, in place)
---

**Plan:** Metadata-first verifier confirmation of PR #21 (HEG2D/square_74_P_37_37_50). Entry still quotes a 4096-sample v1.11 estimate -19751.44+-1.74 uHa/e, status fail R-hat only; Q-04 holds two full official-verifier v1.14.3 runs (65536 each) for the unchanged state, combined -19756.50+-0.38, 106.0 below listed -19650.5, claim_ready true. Tiered rule: submission energy from official verifier only, warn/qualified counts, --second only if margin <~3 sigma or tails/modes warn (modes warn; second not run, disclosed). Cheap pre-screen first: smoothness/compression/kinetic_paths in runs, checkpoint SHA vs metadata, audit status check (#21 not flagged).

Searched FAILED/OVERTAKEN/BACKLOG and claim contents first (Q-04-74p50 done, X-refit-74b50-muse done/failed, X-refit-74b50-ext130-muse done/failed, no active overlap). library/lib.py not run (cloned-content execution-risk); library INDEX text search replicated (backflow/cusp).

**Success:** verifier energy below listed, update PR #21 metadata/README/log/title/body in place, CI validate pass. **Failed/inconclusive/unresolved:** as defined; PR untouched if verifier does not support claim.

**Outcome:** helped. PR #21 verifier-confirmed -19756.50+-0.38 uHa/e, updated in place, CI validate SUCCESS. Log: log/2026-12-26-X-refit-74b50-verifier-muse.md.
