---
item: X-spin-634-physical-refresh
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-29
index_commit: 796b2eaf8430ff74fda68fb1d39519b83581884b
system: J1J2/square_196_P_0.6 (QMBL #634)
method: Verifier hybrid PT v2 with four extra corrected physical guide sweeps between retained draws
prior: X-spin-634-hybrid-mixing failed 32-draw log-amplitude R-hat on v1
baseline: f6b0b5d8 state, v1 verifier 0eda27c6, identical 256 starting configurations and 16-temperature ladders
control: Passed all retained probabilities, 33 dense energy checks within 2.22e−12 per site and signed 4 × 4 control within 0.76 SE of exact
comparison: Log-amplitude ESS/s 2.26x v1, energy difference -0.0000057 ± 0.0000552 per site vs independent archive. No ranking comparison.
retry: Inspect new full pairs on v2 with the standard warm-up, energy tails and independent second sampler before generalizing.
outcome: helped
evidence: diagnostic
evaluator: jjoshua2/verifier 02d8d948cb12a573e8855a3ae8f16f9ff51d7b3f (pt-full-physical-v2), same runtime at fff2a6823660c4bae229644a558cdf5fd2e8df6d
artifacts: https://github.com/jjoshua2/verifier/tree/54d4004743bd7a31a3a110ea9705d7ebd08de46b/experiments/spin_production/refreshed
branch: research-spin-production-20261229
commit: 54d4004743bd7a31a3a110ea9705d7ebd08de46b
pr: https://github.com/jjoshua2/verifier/pull/11
---

**Question and conditions.** Can we improve on the [v1 mixing failure](2026-12-29-X-spin-634-hybrid-mixing-Codex.md) at unchanged thresholds? The revised sampler keeps all full exchanges and adds four fixed, corrected physical paths per draw. It includes the equivalence-tested LU replay improvement. The [protocol, scripts, signed control and archived trajectory](https://github.com/jjoshua2/verifier/tree/54d4004743bd7a31a3a110ea9705d7ebd08de46b/experiments/spin_production/refreshed) include the exact commands. The frozen [14 × 14 periodic state](https://github.com/jjoshua2/open-problems/tree/f6b0b5d874c2d1c7f3eb075d57172647de68944b/research/x-j1j2-sq196-frust/transfer/entry) is in the zero magnetization sector at J₂ = 0.6, square.dat SHA-256 039394b162d6515b12487bc8bcfcd92bc95d54c2b9f26a741a13e30dc61f34a0. Identical starting bytes on both screens. Independent hold-81233 comparison with 64 chains and 384 saved draws each. Use the larger of verifier and 16 starting-group SEs on the hybrid side. Shared Xeon, FP64 isolated C host, eight OpenMP threads, 8192-row chunks.

| Attempt | Sampler, seed and work | Completed | S·S per site ± SE | Checks and limitations |
| --- | --- | --- | --- | --- |
| V2 screen | 9634022, 256 × 16, 2 blocks of 16, archived starts, no scoring warm-up | 8192/8192 | -0.4770278 ± 0.0000454 | 1526.63 sampler seconds, 528 physical swaps, 74 chains without one, 0 frozen. R-hat 1.0037 energy, 1.0152 log amplitude. Energy ESS 8564 bulk, 9022 tail |
| V2 signed 16-site calibration | Hybrid seeds 184229–184232 vs ordinary 761491–761494, 64 chains, 64 guided plus 16 ordinary warm-up | 16384/seed | −0.3370090 ± 0.0004463 hybrid | Exact −0.33734545, ordinary −0.3381846 ± 0.0004575. Maximum hybrid split R-hat 1.0013 or less |
| Runtime checks | Regression suite, isolated CLI and launcher | 192 passed including corrected test rerun, 2 optional skips, 7 launcher tests passed | No score | Fixed stale guide hash in test fixture. PySCF unavailable and optional full Hubbard pair skipped |

**Decision.** The predeclared screen passed, with warnings on rhat, ess, tails, modes. Hill 2.20, 1 of 32 half-pools below two, largest variance share 20.25%. Sensitivity alerts were draw_dominates_variance, chain_dominates_variance. No clipping. The largest observation (chain 228, draw 9) and seven other extremes were rebuilt from the original JAX state with explicit exchanges, agreeing within 5.71e−12 per site. This confirms the calculation but leaves precision sensitive to rare events. The energy difference is -0.10 combined SE versus hold-81233. Bulk energy ESS/s changed by a factor of 1.29. Timing is sensitive to CPU load. Only the moves project to 3.39 hours for 256 sweeps here. Warm-up, energy work and checks remain. The [additional C callback optimization](https://github.com/jjoshua2/verifier/pull/18) is a separate preview.

Opt in only for a **new** pair. This screen establishes no gain relative to the listed −0.476780. No plan, full score or submission. Keep both [ordinary](../claims/X-sq196-06-634-cpu-long-pair.md) and [v1](../claims/X-sq196-06-634-hybrid-pair.md) jobs on their frozen versions. Preserve their eventual findings separately.
