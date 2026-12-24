---
item: X-tri16-rs30-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T07:45Z
branch: muse-tri16-rs30-20261224
---

**Plan:** Own-code Slater-Jastrow-backflow for free cell HEG2D/triangular_16_P_16_0_30 (listed -0.031990687 Ha/e), using the open-shell D_A +/- D_B nodal prescription from library/formulas/open-shell-triangular16-nodal.md (O-26), radial (not angular-transfer) Jastrow/backflow refit at this cell; submit own upstream PR only if fresh direct sampling beats listed by >2-3 SE with compression/crowded, export-clean and parity gates passing.

**What would count as success, and as failure:** Success = fresh direct energy below -31990.687 uHa/e by >2-3 SE, gates pass, PR opened and CI checked. Failure = resolved energy above listed (failed), or measured inside bars/below gate (inconclusive), or blocked/no usable number (unresolved).

**Outcome words (use exactly):** `inconclusive` = measured but inside error bars / below gate; `unresolved` = not measured yet or blocked (no usable number); `failed` = resolved negative.

**If this retries something in FAILED.md or OVERTAKEN.md:** Not a retry of F-086 (7e triangular transfer, compression rejected), F-089/F-092 (square->triangular/angular transfer saturated/costly); this is a native refit at triangular 16P rs30 with the O-26 nodal prescription, radial terms only initially. Prior triangular radial transfer at 26B/30 gave -31952 uHa/e (different instance); square 113/30 ours -31893 vs rival -31851.96 noted as context only. X-triangular-bounds is Heisenberg bounds, unrelated. No live claim or open upstream PR for this cell found 2026-12-24.

**Outcome (2026-12-24, Muse, Muse Spark 1.3): failed.** Best own-code SJB state fresh direct -31878.8 +/- 8.8 uHa/e (sd 480.7, 4096 configs), 111.9 uHa/e above listed -31990.687; no PR opened. Compression/crowded checks clean (no weight hiding); export/parity/CI not run because energy gate failed. Detail: log/2026-12-24-X-tri16-rs30-muse.md. Outcome word: failed = resolved negative.
