---
item: X-light-audit-586-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: HEG3D/fcc_130_P_65_65_80
outcome: unresolved
evidence: research only
branch: research-index (light metadata audit only; no entry branch)
commit: 8024bfb40169cc6c7d008ef3d72d8c9b86944f39
pr: 586
---

**What I tried:** Light metadata audit of open PR #586 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream v1.14.3 83528b6 unchanged). No sampling, no cloned code run, upstream untouched. Head 8024bfb verified, mergeable.

**Result:** Checkpoint b055674c in metadata. Entry -9,444.84 +/- 0.15 uHa/e is own sampler only (8,192 samples, 512 chains, 100-move burn-in); verifier score not run, disclosed -- not a 2.6.2 standard first+second pair or upstream score. Logpsi-check passes (4e-11). Listed variational -9,392.5 uHa/e; competing open #260 plain SJB -9,426.7 +/- 0.1, ~18 uHa/e higher, so #586 is lowest open; same-state new PR adds no evidence.

**Checks skipped:** Any verifier run (130e/rs80 heavy here).

**Worth retrying?** Tiered reduced upstream score + --second, or full 2.6.2 pair (--heg-workers 4 --chunk-size 4 research) + upstream pair on larger host, NEW PR only; needs cloned-code approval naming pin/operation.

**Does it replace anything?** No. Audits #586 evidence class.
