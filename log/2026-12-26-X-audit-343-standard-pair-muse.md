---
item: X-audit-343-standard-pair-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-26
system: Heisenberg/shuriken_216_P
outcome: unresolved
evidence: official verifier attempt (research-stable 2.1 recheck, no scorecard)
branch: research-index
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/343
---

**What I tried:** Mark relayed Claude audit (research-stable 2.1 in research-index; 438 entries examined, fresh estimates for 44 affected). Verified at research-index head 379413f (claim 8d2661d): VERIFIER_AUDIT.md prioritizes #343/#344 warm-up sensitivity, then #183, then HEG #98/#158/#336; all 44 need a standard pair before relying on reported precision. #343 submitted -0.43949113+-0.0000128/site (short burn-in 16/4096 sweeps, Hill tails 1.82/1.85 sigma unreliable), audit diagnostic -0.4396870+-0.0001864 (4 chains x 256, 4096 burn, C++ sampler). Claimed first after FAILED/OVERTAKEN/BACKLOG/library INDEX and claim contents (X-pyrochlore-shuriken paused, entry done). Pinned inputs prepared via `library/recheck.py 343 --prepare`: checkpoint c57779ef..., state a3b4d3d6..., instance 73d2143e..., all SHA-verified, matching live PR head 230df35. Environment: research venv Python 3.12.3, netket 3.23.0, jax 0.8.3 (requirements pinned; research-stable 71ff5a2, upstream pin 83528b6).

**Result:** Unresolved (Muse), no usable standard-pair number, upstream PR #343 unchanged. Attempt 1 `recheck.py 343 --dir runs/343 --max-hours 4` (seeds 2985390168/613496813 recorded in plan before scoring) failed at state load: unshare isolation unavailable in this VM (mount /proc not permitted). Attempt 2, same predeclared seeds, QMBL_CHILD_SANDBOX=0 for the pinned code: first sampler (PT, 256 chains x 16 replicas, 65536 samples) OOM-killed in ~102 s, no scorecard. Attempt 3, direct `verify.py pair` same inputs/seeds with --chunk-size 4 and XLA preallocate off: OOM-killed in ~43 s, no scorecard. The JAX state's per-configuration pair-bond einsum at N=216 under PT chain vmap exceeds this VM's ~6 GiB shared memory; original entry used a fast.cpp host kernel (first sampler 7.9 h on 4 cores) and the audit diagnostic a separate C++ sampler.

**Checks skipped:** second sampler not reached; no gates/energy to report. library/lib.py not run (cloned-content execution-risk); INDEX text search replicated.

**Retry:** GPU or larger-RAM host, or a pinned compiled host/fast.cpp kernel route accepted by the pair runner with amplitude/kinetic comparison to the packaged JAX state; keep seeds 2985390168/613496813 or record fresh seeds before scoring. Next audit priorities #344, #183, then HEG #98/#158/#336.
