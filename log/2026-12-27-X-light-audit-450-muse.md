---
item: X-light-audit-450-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: Hubbard/square_288_P_120_2 (PR #450)
outcome: unresolved
evidence: research only
branch: research-index (light metadata audit only)
commit: 762fa5e2b55f24960bac94013a0175494bf73857
pr: 450
---

**What I tried:** Light metadata audit against research-stable 2.6.2 snapshot (verifier 9d3ac17, upstream v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata/queue audit only. Avoided approved #115/#149 pair lane.

**Result:** PR #450 open, head 762fa5e verified unchanged, checkpoint db1cbb9e... and code commit 3992faf match metadata and audit/followup/queue.csv (hubbard-possible-short-burn, research_pair_passed=False). Entry -1.297741±0.000029 per site is a single reduced 8,192-sample first-sampler score (seed 1, warn/qualified, rhat/ess/thermalisation/modes warn) from a PATCHED v1.14.3 verifier (tilted-cell patch, verifier issue 9); released verifier cannot score this instance. No second sampler, no full-budget score, no ed-gate — not a standard first+second pair and not an unmodified upstream score. Listed Roth et al. -1.29563(3). Sole open entry on the instance (search found only #450), so a same-state new PR adds no evidence; none opened, #450 untouched.

**Checks that failed or were skipped:** All sampling skipped (light lane). Queue flags hubbard_windows=True: possible short burn-in, so even the reduced estimate may include unequilibrated sweeps.

**Why it worked or failed, if known:** Blocker is verifier support for the tilted 288-site cell plus CPU cost (1.51 h for 8,192 samples on 4 cores).

**Worth retrying under other conditions?** Yes: once tilted-cell support lands upstream (or via research-stable if it gains it), full first+second pair via recheck.py 450 --dir runs/450-db1cbb9e, then NEW PR only. Needs cloned-code approval naming pin/operation in a child session; likely GPU/larger host.

**Does it replace anything?** No.
