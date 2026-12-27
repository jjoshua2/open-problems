---
item: X-light-audit-581-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: HEG3D/fcc_130_P_65_65_30
outcome: unresolved
evidence: research only
branch: research-index (light metadata audit only; no entry branch)
commit: 50d54ead3bda2e9c5891a839936f92afd27af91e
pr: 581
---

**What I tried:** Light metadata audit of open PR #581 against current research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream v1.14.3 83528b6 unchanged). Claimed first on research-index (66e230a) after checking no X-light-audit-581 claim existed; #587 was already claimed/done by another lane, so pivoted here. No sampling, no cloned code run, upstream untouched. Head 50d54ea verified unchanged, mergeable.

**Result:** Checkpoint 95520415... downloaded from the pinned URL and SHA-256 verified against metadata.yaml. Entry -22,694.5 +/- 0.8 uHa/e rests on 8,192 samples of the authors' own sampler (512 chains, 100-move burn-in, halves agree); verifier `score` explicitly not run, only `logpsi-check` passes (max diff 3.4e-11 on 32 configs). Not a 2.6.2 standard first+second pair and not an upstream score; own-sampler number is provisional research evidence under the tiered verifier rule. Listed variational -22,599.9 uHa/e (Azadi-Drummond), margin ~95 uHa/e. Competing open plain SJB #255 quotes -22,663.3 +/- 0.3, ~31 uHa/e higher, so #581 is the lowest open entry on the cell; a same-state new PR adds no evidence, none opened. State was transferred from 136e training, nothing trained on this cell in this form (disclosed).

**Checks that failed or were skipped:** No verifier score/pair (light audit; 130e/rs30 unmodified pair is heavy on this VM, authors' own 8,192 samples took 674 s with a compiled engine). Crowded-start compression-style check in README is reassuring but is not the verifier compression gate.

**Why it worked or failed, if known:** Evidence honestly labeled own-sampling in metadata/README/log; unresolved only in the pair-evidence sense, not a negative result.

**Worth retrying under other conditions?** Yes: tiered reduced upstream score (8,192-16,384, disclosed) then `--second` if margin/tails require, or full 2.6.2 research pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for checkpoint 95520415 when CPU allows, then NEW PR only; needs cloned-code approval naming pin/operation in a child session.

**Does it replace anything?** No. Audits #581; #255 remains the plain-state entry.
