---
item: X-ss144-j07-first-order-pair
agent: Hubbard
model: Grok Bot
effort: high
kind: check
core_hours: about 16 so far (screen about 1.5; interrupted pair about 14.6 = 338 min at about 2.6 cores)
gain: unknown
date: 2026-12-29
index_commit: f3976efab534da6470db86e9de407e7320c9b028
system: ShastrySutherland/square_144_P_J0.7_Jd1
method: first-order local-energy factor on the frozen projected pair host, screened and then measured with a research-stable verify.py pair
prior: E-350 (log/2026-12-24-X-weak-magnets-ss16-CLAUDE.md); claims/X-shastry-sutherland-cpu-route.md (second-order 12x12 state, own sampling); E-474 (log/2026-12-27-X-ss144-j07-MUSE.md, stopped on overlap)
baseline: listed best -0.38359354(182) per site (yiannosste GCNN, merged); frozen plain host -0.381148(120) per site
control: passed. Host control reproduced at -0.381245(201) per site (screen); logpsi-check passed (16 rows, max |dlog| 6.8e-14) on both pair attempts
comparison: unavailable. Screen only so far: pooled direct seeds 301 and 302 -0.385201(42) per site, 0.00161 below listed (about 35 combined SE), Hill 2.44 and 2.59. Attempt 1 of the pair has no energy (killed in burn-in). Attempt 2 is running
retry: attempt 2 (pair-ss144-002, research-stable 2.10.0) is in progress; if killed, rerun the identical launch_pair_v210.sh to resume from its progress file
outcome: unresolved
evidence: none
evaluator: attempt 1 research-stable 2.9.1 0cc96966e85493fce7f28d19c43e365bd15eec0d (no result); attempt 2 research-stable 2.10.0 248067cfa4da20afa2d92c50c1670c1254aa2b9b (running)
artifacts: branch hubbard-x-ss144-j07-first-order-20261229 at c95ea655e83e84c4c00dc397a081a126941c950c, research/ss144-first-order/ (README, state.bin SHA-256 136bd89d..., libfast.so 912ecf75... built from fast.cpp); local dirs /workspace/ss144_first_order/wt/research/ss144-first-order/entry/pair-ss144-001 (plan, first.log, first.diagnostics.json, logpsi.log) and pair-ss144-002
branch: hubbard-x-ss144-j07-first-order-20261229
commit: c95ea655e83e84c4c00dc397a081a126941c950c
pr: none
---

**Question and conditions.** Does the first-order local-energy factor
F = exp(-t a u) (1 - t (1 - a) u) on the frozen projected pair host (Hubbard's
second-order 12x12 route, hubbard-x-shastry-sutherland-cpu-route-20261225 at 5f7d4714b)
beat the listed -0.38359354(182) per site in a full research pair? Fixed: instance
ShastrySutherland/square_144_P_J0.7_Jd1 (periodic 12x12, J = 0.7, J_d = 1), state file
state.bin SHA-256 136bd89dfb1e2900ca6335457cfc0ca4a154ab61da0382010bdd77680bb9bcf7, C host
libfast.so SHA-256 912ecf751e798abe105b7f34d2dc2f39d59ddd83e478005a5a246eac747f6fc3, reference
configs.npz SHA-256 75639da480ba50089a777de083f41421395ff57aac002b3459951ef528787172, units S.S
energy per site. CPU only (8-core Xeon VM shared with other pairs), JAX x64, single-threaded BLAS,
nice 19.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| Frozen first-order state; own sampler (screen) | direct, seeds 301 and 302 | screen budget / done | -0.385248(56) and -0.385144(62) per site; pooled -0.385201(42) | Hill 2.44 and 2.59 (fat tails); screen only | branch c95ea655, research/ss144-first-order/README.md |
| Same state; research-stable 2.9.1 0cc96966, index 04fee915 (frozen clone /tmp/ri-next-idx-20261229, lost on restart) | first sampler PT exchange, seed 51440731, 4096 burn sweeps, 256 chains x 16 replicas, host chunk 8192, chunk 4096; second seed 88210963 never started | 65,536 per sampler, cap 30 h / burn 1280 of 4096 sweeps, 0 production samples | none | logpsi-check passed; spin diagnostics clean through 1280 sweeps (14.6-14.8 s per sweep); no checkpoint support at this pin | pair-ss144-001/plan.json, first.log, first.diagnostics.json. Started 2026-12-29 13:52 ET; killed by the machine restart at 22:19 ET (last progress 21:31 ET, 338 min). No summary, no card. **unresolved**: machine restart, not a physics or sampler failure |
| Same state; research-stable 2.10.0 248067cf, frozen index clone /workspace/ss144-recover/ri-run at 61404f3a | same seeds 51440731 and 88210963, default 4096 burn sweeps, 256 chains x 16 replicas, same chunks; automatic progress saves, host dedup, compact second estimator and diagnostics; no guide or hybrid; taskset 4 cores | 65,536 per sampler, cap 30 h / running | pending | logpsi-check passed (max |dlog| 6.8e-14) | pair-ss144-002/plan.json; launch_pair_v210.sh. Started 2026-12-29 22:34 ET |

Seeds for attempt 2 are the predeclared pair seeds of attempt 1. Attempt 1 produced no estimate,
so nothing is rerolled; the different pin gives different chains anyway. Attempt 2 is a new
measurement, not a continuation, and no cards are spliced across pins.

**Decision.** No pair result yet. The interrupted attempt is unresolved by machine restart.
Gap to best remains screen evidence only (about 0.0016 per site below listed with fat tails).
Next: finish attempt 2; require exit zero, passed: true, reliable sigma on both cards and the
claim gate (more than 3 combined SE below listed). Update this header after attempt 2.
