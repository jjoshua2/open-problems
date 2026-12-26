---
item: X-refit-26b10-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-26
branch: submit-heg2d-26-P-13-13-10-three-body-20261217 (upstream PR #45, in place)
---

**Plan:** Metadata-first verifier confirmation of PR #45 (HEG2D/square_26_P_13_13_10). Entry still quotes own-sampling -85533.3+-20.9 uHa/e, no full verifier; Q-04 holds two full official-verifier v1.14.3 runs (65536 each) for the unchanged state. Tiered rule: submission energy from official verifier only, warn/qualified counts, --second only if margin <~3 sigma or tails/modes warn. Cheap pre-screen first: smoothness (no MIC kink), kinetic_paths/compression in runs, checkpoint SHA vs metadata, VERIFIER_AUDIT/status check.

Searched FAILED/OVERTAKEN/BACKLOG and grepped all 484 claim contents first (Q-04-26b10 done, X-refit-26b10-muse done, no active overlap; lower pair-motion PR #303 open for same cell, #45 left open). library/lib.py not run (cloned-content execution-risk); library INDEX text search replicated.

**Success:** verifier energy below listed, update PR #45 metadata/README/log/title/body in place, CI validate pass. **Failed/inconclusive/unresolved:** as defined; PR untouched if verifier does not support claim.

**2026-12-26:** done, helped. PR #45 verifier-confirmed -85505.50+-3.39 uHa/e, updated in place, CI pass. See log/2026-12-26-X-refit-26b10-verifier-MUSE.md.
