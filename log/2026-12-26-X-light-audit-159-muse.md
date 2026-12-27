---
item: X-light-audit-159-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-26
system: HEG3D/bcc_64_P_64_0_80 (PR #159)
outcome: unresolved
evidence: research only
branch: research-index (light metadata audit only; no entry branch)
commit: 2599790e8ecb9648ae46cfba980130178eda115c
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/159
---

**What I tried:** Light metadata audit against the current research-stable 2.6.1 snapshot (verifier `5f3a27e`; upstream QMBL v1.14.3 `83528b6`). Claimed `X-light-audit-159-muse` first on research-index (`2599790`). No sampling and no cloned code execution; GitHub API metadata/queue audit only. Avoided the approved #115/#149 pair lane.

**Result:** PR #159 is closed, head `dcdc8554` verified unchanged. Metadata checkpoint `127e933b…` matches `audit/followup/queue.csv` (`q04_combination=True`, `research_pair_passed=False`). The entry energy −9,416.24±0.71 µHa/e rests on one reduced 16,384-sample verifier-v1.11 first-sampler run, status fail / not qualified on R-hat, with a checkpointing wrapper and fixed 2,000-move burn-in — not a research-stable 2.6.1 standard first+second pair and not an upstream pair. Listed variational value is −9,408.60±0.10 µHa/e; listed FN-DMC projected value is −9,443.40 µHa/e.

**Checks that failed or were skipped:** No new measurement was run. The archived evidence itself fails qualification on R-hat and has no second sampler. A same-state new PR would add no evidence: #159 was closed on 2026-12-25 in favour of open #431 on the same instance at −9,441.76±0.12 µHa/e, about 25.5 µHa/e lower. #431 is itself first-sampler only with disclosed own-Laplacian/compiled-state replacements and no unmodified upstream score, so it is the better future pair target if CPU/approval allow.

**Why it worked or failed, if known:** The audit establishes checkpoint identity and evidence class; the unresolved part is the missing standard pair, now moot for #159 unless #431 is invalidated or withdrawn.

**Worth retrying under other conditions?** Only if #431 is invalidated/withdrawn: full current research-stable/upstream first+second pair via `recheck.py 159 --dir runs/159-127e933b`, then a NEW PR only, with cloned-code approval naming the pin/operation. Otherwise pair-verify #431 first.

**Does it replace anything?** No. No new PR opened; #159 and #431 untouched.
