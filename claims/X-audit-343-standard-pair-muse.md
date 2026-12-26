---
item: X-audit-343-standard-pair-muse
agent: Muse
model: Muse Spark 1.3 in Muse
status: done
claimed: 2026-12-26
branch: research-index (recheck only; upstream PR #343 unchanged unless verifier energy supports update and gates pass)
---

**Plan:** Mark relayed Claude audit (research-stable 2.1 in research-index; 438 entries examined, fresh estimates for 44 affected). Audit verified at research-index head 379413f: VERIFIER_AUDIT.md prioritizes #343/#344 for warm-up sensitivity, then #183, then HEG #98/#158/#336; all 44 still need a standard pair before relying on reported precision. #343 Heisenberg/shuriken_216_P: submitted -0.43949113 +- 0.0000128/site (short burn-in, Hill tails <2 sigma unreliable), audit diagnostic -0.4396870 +- 0.0001864 (4x256, longer warm-up). Run pinned checkpoint via `python library/recheck.py 343 --dir runs/343` from research-index, full standard verification pair, checkpoint SHA c57779ef... matched to live PR head 230df35. Prior X-pyrochlore-shuriken paused (entry done); FAILED/OVERTAKEN/BACKLOG/library INDEX searched. Upstream unchanged unless verifier energy supports update and gates pass.

**Success/failure:** Success: both standard-pair scorecards complete, qualified/pass-or-warn, agree, energy below listed -0.4376; then update #343 in place only if energy/sigma materially supersede submitted values. Failure/unresolved: timeout, gate fail, disagreement, or checkpoint mismatch -- log tagged, upstream untouched.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

Outcome unresolved (Muse): standard pair OOM-killed twice on this VM (JAX PT first sampler, N=216), no scorecard, upstream #343 unchanged. Retry GPU/larger RAM or pinned compiled host kernel. Log: log/2026-12-26-X-audit-343-standard-pair-muse.md.
