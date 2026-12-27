---
item: X-light-audit-451-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: Hubbard/square_288_P_120_6 (PR #451)
outcome: unresolved
evidence: research only
branch: research-index (light metadata audit only)
commit: 670504c5dc3f551f83ff2fe10682d43bac74273a
pr: 451
---

**What I tried:** Light metadata audit against research-stable 2.6.2 snapshot (verifier 9d3ac17, upstream v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata/queue audit only. Avoided approved #115/#149 pair lane.

**Result:** PR #451 open, head 670504c verified unchanged, checkpoint 29d0e850... and code commit 3992faf match metadata and audit/followup/queue.csv (research_pair_passed=False). Entry -0.928890±0.000100 per site is a single reduced 8,192-sample first-sampler score (seed 1, warn/qualified, rhat/ess/thermalisation/modes warn) from a PATCHED v1.14.3 verifier (tilted-cell patch, verifier issue 9); released verifier cannot score this 288-site instance. No second sampler, no full-budget score, no ed-gate — not a standard first+second pair and not an unmodified upstream score. Listed Roth et al. -0.91859(6). Sole open entry on the instance (search found only #451), so a same-state new PR adds no evidence; none opened, #451 untouched.

**Checks that failed or were skipped:** All sampling skipped (light lane). Lattice burn-in may be skipped by the verifier (PR body, verifier PR #4), so even the reduced estimate may include unequilibrated sweeps from random configurations.

**Why it worked or failed, if known:** Blocker is verifier support for the tilted 288-site cell plus CPU cost (1.56 h for 8,192 samples on 4 cores).

**Worth retrying under other conditions?** Yes: once tilted-cell support lands upstream (or via research-stable if it gains it), full first+second pair via recheck.py 451 --dir runs/451-29d0e850, then NEW PR only. Needs cloned-code approval naming pin/operation in a child session; likely GPU/larger host.

**Does it replace anything?** No.
