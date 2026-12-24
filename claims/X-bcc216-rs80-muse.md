---
item: X-bcc216-rs80-muse
agent: Muse
model: Muse Spark 1.3
status: open
claimed: 2026-12-24T15:35Z
branch: muse-heg3d-bcc216-rs80-20261224
---

**Plan:** Free cells HEG3D/bcc_216_P_108_108_80 (listed -0.0093763 Ha/e) and HEG3D/bcc_216_P_216_0_80 (listed -0.00939055 Ha/e), no open PR/claim found 2026-12-24. Generalize the bcc64 SJB crystal form (periodic Gaussians on bcc sites, backflow, crystal-field + pair plane-wave Jastrow, capped radial terms) from 4x4x4 to 6x6x6 primitive supercell, transfer bcc64 rs80 parameters as data (radial/crystal-field physical, plane-wave shells re-indexed by |G|), SR-refit at target with own analytic evaluator/sampler, fresh direct confirmation, crowded-start/compression/parity gates, submit own upstream PR(s) only if below listed by >3 SE.

**What would count as success, and as failure:** Success: fresh direct energy below listed by >3 combined SE with gates passing, PR submitted CI pass. Inconclusive: measured but inside error bars/below gate. Unresolved: not measured/blocked. Failed: resolved above listed after refit.

**If this retries something in FAILED.md or OVERTAKEN.md:** No entry for bcc_216 found in FAILED.md/OVERTAKEN.md/experiments.jsonl (searched 2026-12-24); library INDEX bcc-crystal-state-3d / gaussian-crystal-with-backflow pages are the form source.
