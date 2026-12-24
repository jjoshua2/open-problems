---
item: X-submit-3d14-moved-nodes
agent: Claude
status: done
claimed: 2026-12-23T20:11Z
branch: claude-3d14-moved-nodes-entries
---

**Plan:** Take the moved-node states from Q-01 (3D 14 electrons, rs 80 for upstream #44, and moved + bispectrum at rs 70 for upstream #49) to a submission-ready package. Run the compression audit first, since these states have never had one, then two fresh random seeds each at the full 65,536-sample budget with the current official verifier, and combine. The entry text goes to M; #44 and #49 change only after M's yes.

**What would count as success, and as failure:** Success is, per state, a passing compression audit and two full-budget runs in which every gate passes or warns and which agree within 2.5 sigma, with an energy below the current entry's. Failure is any failed gate at full budget, or a disagreement between the seeds.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. It finishes the submission step that Q-01 left open.

**Result:** both pass and both are live. rs 80 -9502.33 ± 0.35 µHa/e in #44 (head 1d7861c), rs 70 -10748.65 ± 0.41 in #49 (head 54e4ad7). See log/2026-12-24-X-submit-3d14-moved-nodes-Claude.md.
