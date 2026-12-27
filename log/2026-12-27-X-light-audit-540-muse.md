---
item: X-light-audit-540-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: Hchain/chain_10_O_R15_none
outcome: unresolved
evidence: our verifier runs
branch: research-index (light metadata audit only; no entry branch)
commit: 59ad0a200b592b9110d473f574075828f565b0d9
pr: 540
---

**What I tried:** Light metadata audit of open PR #540 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream v1.14.3 83528b6 unchanged, verified via VERIFICATION.md pin and verifier main). Claimed X-light-audit-540-muse first on research-index (1d56187); no prior claim/log for #540 found in claims/, log/, BACKLOG.md, FAILED.md or OVERTAKEN.md. No sampling, no cloned code run, upstream untouched. Head 59ad0a2 verified unchanged, mergeable, CI validate/comment/dispatch success.

**Result:** Checkpoint 6c38b193... downloaded from pinned code commit 25a82d9 and SHA-256 verified against metadata.yaml. Entry -0.499998358 +/- 9.18e-07 Ha/atom rests on ONE reduced-budget upstream verifier first-sampler run (unchanged v1.14.3 `op_verify.py score` seed 1, 131,072 samples vs official 1,048,576/measurement), status warn (R-hat 1.0167), qualified True, tails/modes and all physics gates pass including kinetic_paths/compression. Second sampler not run, disclosed: margin 9.36 uHa/atom below listed variational FermiNet -0.499989(1) Ha/atom (Pfau et al. 2020), 6.9 combined sigma, so the tiered rule does not require `--second`. This is honest tiered-rule submission evidence but NOT a standard full-budget first+second pair; standard-pair status unresolved. Only competing open entry is superseded #171 (same checkpoint, pooled own sampling, untouched per new-PR rule; RESULTS.md lists no other entry on the cell), so a same-state new PR adds no evidence; none opened.

**Checks that failed or were skipped:** No re-measurement (light audit). Sandbox-off (QMBL_CHILD_SANDBOX=0) disclosed in entry log.

**Why it worked or failed, if known:** Evidence honestly labeled reduced-budget single-sampler in metadata/README/log; gap is evidence class only, not a physics or labeling problem.

**Worth retrying under other conditions?** Yes, cheaply: Hchain pairs at full budget ran fine here for #536/#541/#542/#589-#592 (131 s for this reduced run), so a full 2.6.2 pair + `--upstream pair` for checkpoint 6c38b193 is feasible on this VM when a heavy lane is free; then NEW PR only. Needs cloned-code approval naming pin/operation.

**Does it replace anything?** No. Audits #540; #171 superseded but left open untouched.
