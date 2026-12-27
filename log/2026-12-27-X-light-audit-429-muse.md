---
item: X-light-audit-429-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: Heisenberg/pyrochlore-2x4x6_192_P (PR #429)
outcome: unresolved
evidence: research only
branch: research-index
commit: 3796171ae79015bf6a94dfecb206ede53ff920bc
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/429
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against current research-stable **2.6.2** snapshot
(`jjoshua2/verifier 9d3ac17`), paired with unchanged upstream QMBL v1.14.3
(`83528b6`). Claimed `X-light-audit-429-muse` first (`3796171`), then matched
PR #429 head/metadata against `audit/followup/queue.csv`, inspected
`audit/runs/429-warmup.json` / `429-long.json`, and searched open PRs on the
same instance.

**Result:** PR #429 is open, head `f7109f6`, checkpoint
`140a20242f6b517d8bfd1f107f000efab5d9b12f9f4a977c7bf1802cf1ebc65f` matches
entry metadata and audit queue (group original open, initial_reason
spin-short-burn, `spin_repeat=True`, `research_pair_passed=False`). Entry
energy **-0.496657 +- 0.000024 /site** rests on two full-budget v1.14.3 runs
(first -0.496672+-0.000033, second -0.496640+-0.000034, both warn/qualified,
agree 0.7 sigma) -- a first+second pair in form, but **not** a current
research-stable standard pair: lattice burn-in was shortened to 16 of 4,096
sweeps (verifier issue 2), Hill tail indices 1.79/1.89 (<2, sigma unreliable),
second run warns rhat/thermalisation/modes, and the sampled state was the
C++ `fast.cpp` version (JAX submitted version only logpsi-checked, not
scored). Listed variational -0.4915(2). Audit sensitivity runs are
diagnostic only (claim_ready false): long-burn own-sampler mean
-0.49620+-0.00039 between chains, consistent within its larger error. No
competing open entry on Heisenberg/pyrochlore-2x4x6_192_P (#429 sole open),
so a same-state new PR would add no evidence now. No new PR; #429 untouched.

**Checks that failed or were skipped:** No measurement (light lane);
full-warmup standard pair still not run for this checkpoint; 2.6
`--spin-batch` route not exercised.

**Why it worked or failed, if known:** Evidence classification clear from
metadata + queue; shortened burn-in and heavy tails are the open caveats,
already disclosed in the entry.

**Worth retrying under other conditions?** Yes, when CPU allows: full
current research-stable/upstream first+second pair with full warm-up via
`python "$INDEX/library/recheck.py" 429 --dir runs/429-140a2024`
(consider `--spin-batch` for this 192-site spin state), then NEW PR only,
with cloned-code approval naming pin/operation.

**Does it replace anything?** No. Records #429 evidence is a
shortened-burn-in first+second pair with unreliable-sigma tail warnings,
sole open entry on Heisenberg/pyrochlore-2x4x6_192_P.
