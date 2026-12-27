---
item: X-light-audit-583-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: HEG3D/fcc_130_P_65_65_50
outcome: unresolved
evidence: research only
branch: research-index (light metadata audit only; no entry branch)
commit: 27d59f5050e18aaca3bd5a740d1ad97c7821ba29
pr: 583
---

**What I tried:** Light metadata audit of open PR #583 against current research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream v1.14.3 83528b6 unchanged). Claimed first on research-index after checking no X-light-audit-583 claim existed (#581/#584/#585/#586/#587 already claimed by other lanes). No sampling, no cloned code run, upstream untouched. Head 27d59f5 verified unchanged, mergeable.

**Result:** Checkpoint 7c5cc341... downloaded from the pinned URL and SHA-256 verified against metadata.yaml. Entry -14,478.17 +/- 0.30 uHa/e rests on 8,192 samples of the authors' own sampler (512 chains, 100-move burn-in, halves -14,478.01/-14,478.32); verifier `score` explicitly not run, only `logpsi-check` passes (max diff 6.2e-11 on 32 configs). Not a 2.6.2 standard first+second pair and not an upstream score; own-sampler number is provisional research evidence under the tiered verifier rule. Listed variational -14,357.1 uHa/e (Azadi-Drummond 2022), margin ~121 uHa/e. Plain SJB state on this cell quotes -14,452.4 +/- 0.2 (README), ~26 uHa/e higher, so #583 is the lowest known entry on the cell; a same-state new PR adds no evidence, none opened. State transferred from 136e training, nothing trained on this cell in this form (disclosed).

**Checks that failed or were skipped:** No verifier score/pair (light audit; 130e/rs50 unmodified pair is heavy on this VM, authors' own 8,192 samples took 447 s with a compiled engine).

**Why it worked or failed, if known:** Evidence honestly labeled own-sampling in metadata/README/log; unresolved only in the pair-evidence sense, not a negative result.

**Worth retrying under other conditions?** Yes: tiered reduced upstream score (8,192-16,384, disclosed) then `--second` if margin/tails require, or full 2.6.2 research pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for checkpoint 7c5cc341 when CPU allows, then NEW PR only; needs cloned-code approval naming pin/operation in a child session.

**Does it replace anything?** No. Audits #583 only.
