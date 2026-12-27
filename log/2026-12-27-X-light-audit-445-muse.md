---
item: X-light-audit-445-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: HEG2D/square_69_P_69_0_75
outcome: unresolved
evidence: research only
branch: research-index (light metadata audit only; no entry branch)
commit: 62a94107e26b798073a5d7fdbdd59edac4e949d9
pr: 445
---

**What I tried:** Light metadata audit of open PR #445 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream v1.14.3 83528b6 unchanged). No sampling, no cloned code run, upstream untouched. Head 62a9410 verified, mergeable.

**Result:** Checkpoint bdf84e27... downloaded from pinned code commit a158869c and SHA-256 verified against metadata.yaml. Entry -13,491.12 +/- 0.07 uHa/e rests on ONE full-budget (65,536) first-sampler run with verifier v1.14.3 sampler/gates/statistics, warn/qualified (modes/rhat/tails warn, Hill tail 1.04 so sigma unreliable), but local energy from authors' own exact Laplacian and log|psi| from a compiled copy; second sampler not run and unmodified op_verify.py score not run, all disclosed. Not a 2.6.2 standard first+second pair or upstream score. Listed variational -13,430.50 +/- 0.50 uHa/e; #445 is sole open entry on the cell (#181 closed, ~27 uHa/e higher), so same-state new PR adds no evidence; none opened. Not in audit queue (queue row is closed #181).

**Checks that failed or were skipped:** Standard pair not run (light audit; authors' single run took 102 min on 4 cores under load, 69e pair heavy here).

**Why it worked or failed, if known:** Evidence honestly labeled first-sampler-only with replacements; unresolved only in pair-evidence sense.

**Worth retrying under other conditions?** Yes: full 2.6.2 research pair (--heg-workers 4 --chunk-size 4, same both samplers) + upstream pair for checkpoint bdf84e27 when CPU allows, then NEW PR only; needs cloned-code approval naming pin/operation.

**Does it replace anything?** No.
