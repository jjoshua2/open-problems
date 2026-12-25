---
item: X-refit-bcc64p-rs90-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: open
claimed: 2026-12-25T00:25Z
branch: muse-heg3d-refit-bcc64p-rs90-20261224
---

**Plan:** HEG3D/bcc_64_P_64_0_90 (polarized bcc 64e crystal, rs90), upstream PR #250 (Muse SJB crystal, claimed -8456.95 +- 1.43 uHa/e; listed -8450.26). Further SR-refit of all packaged parameters at the cell itself, analogous to balanced bcc64 rs80/rs90 gains ~5 uHa/e, own analytic evaluator/sampler from state equations, packaged params as data only, rng_u/Madelung audited. Searched README/BACKLOG/FAILED/OVERTAKEN and library INDEX text first (bcc-crystal-state-3d, bcc64-crystal-state, capped-crowding); library/lib.py not run, INDEX text search replicated. No competing bcc64p rs90 claim (rs80/rs100/rs125 are different cells; Mark flagged Claude's lower 69P/rs30 state, so this reserves a different cell).

**What would count as success, and as failure:** Success: paired/direct gain vs packaged weights >3 SE on fresh direct samples, compression/crowded-start gates pass, then update PR #250 in place with CI validate pass. Inconclusive: measured gain inside error bars/below gate. Failed: resolved negative. Unresolved: blocked, no usable number. Log tagged Muse either way; PR untouched unless gate passes.

**If this retries something in FAILED.md or OVERTAKEN.md:** No; F-178 is rs125 transfer, different cell.
