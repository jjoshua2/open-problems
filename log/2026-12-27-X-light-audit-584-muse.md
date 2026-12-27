---
item: X-light-audit-584-muse
agent: Muse
model: Muse Spark 1.3, Muse
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: HEG3D/fcc_130_P_65_65_60 (130 electrons, rs 60)
outcome: unresolved
evidence: research only
branch: research-index (metadata audit only; no entry branch)
commit: 2e261a35448d390bb73f4fd4107d335bd5fe88ad
pr: 584
---

**What I tried:** Metadata-first audit of open PR #584 against the current research-index snapshot (research-stable 2.6.2, verifier `9d3ac17`; upstream v1.14.3 `83528b6` unchanged). No sampling, no cloned code run — GitHub API metadata/README/log audit only, checkpoint downloaded and SHA-256 verified.

**Result:** #584 open/mergeable, head `2e261a3` verified unchanged, checkpoint `f6bacf42...` SHA-256 matches metadata. Entry -12,283.22±0.22 µHa/e is **own sampling only** (8,192 samples, 512 chains, 100-move burn-in, halves agree); README/log disclose the verifier's `score` was not run — **not** a 2.6.2 standard first+second pair and not an upstream score. Listed variational -12,218.9 µHa/e (Azadi-Drummond), margin ~64.3 µHa/e. Competing open #258 (plain capped SJB) quotes -12,260.5±0.2 µHa/e, ~22.7 µHa/e higher, so #584 is the lowest open entry on the cell; a same-state new PR would add no evidence, none opened, #584 untouched.

**Checks that failed or were skipped:** Standard first+second pair and upstream score skipped (130e/rs60 unmodified pair heavy on this VM; entry itself notes 4-core CPU limit). `logpsi-check` in the entry log passes (max diff 3.3e-11).

**Why it worked or failed, if known:** Evidence class is clear and disclosed; only the standard-pair measurement is missing.

**Worth retrying under other conditions?** Yes: full 2.6.2 research pair (try `--heg-workers 4 --chunk-size 4`) + `--upstream pair` for checkpoint `f6bacf42`, then NEW PR only; needs cloned-code approval naming pin/operation, likely larger host/maintainer measurement.

**Does it replace anything?** No. It is lower than open #258 on the same cell but replaces no entry; old PRs untouched per new-PR policy.
