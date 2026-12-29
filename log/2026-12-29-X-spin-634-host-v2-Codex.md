---
item: X-spin-634-host-v2
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-29
index_commit: 369e5b918fed46f40d27137d4936aef2fc5824d1
system: J1J2/square_196_P_0.6 (QMBL #634)
method: Identical NetKet local energies using verifier PR 18 and corrected hybrid v2 with C host
prior: X-spin-634-physical-refresh, X-spin-634-hybrid-mixing, X-sq196-06-634-guided-burn-timing, E-496
baseline: Frozen state at f6b0b5d8, square.dat SHA256 039394b162d6515b12487bc8bcfcd92bc95d54c2b9f26a741a13e30dc61f34a0, stable fff2a682
control: Same NetKet connections, order, input multiplicity, FP64 state, guide and independent dense checks with and without C input reuse
comparison: All 320 complex local energies identical. 42.95% fewer C rows in the 256-draw timing test.
retry: On another deterministic row-independent spin host, compare identical inputs and check total pair throughput and tails.
outcome: helped
evidence: diagnostic
evaluator: research 2.9.1 0cc96966e85493fce7f28d19c43e365bd15eec0d with NetKet 3.23.0, JAX 0.8.3, isolated C host
artifacts: https://github.com/jjoshua2/verifier/tree/f349a35593307be9029445d1cc985ddf0af3d89a/experiments/spin_host
branch: research-spin-host-dedup-20261229
commit: f349a35593307be9029445d1cc985ddf0af3d89a
pr: https://github.com/jjoshua2/verifier/pull/18
---

**Scope.** [Commands, scripts and raw arrays](https://github.com/jjoshua2/verifier/tree/f349a35593307be9029445d1cc985ddf0af3d89a/experiments/spin_host) test repeated C inputs on the first energy calculation for the [frozen square 196 state](https://github.com/jjoshua2/open-problems/tree/f6b0b5d874c2d1c7f3eb075d57172647de68944b/research/x-j1j2-sq196-frust/transfer/entry). The callback preserves every row and weight before reduction. It has no effect on proposals or the independent second estimator.

| Attempt | Inputs and settings | Completed | Result |
| --- | --- | ---: | --- |
| Initial stress fixture | Archived v2 draw numbering | 0 | One-based draw 32 was out of bounds. Fixed indexing before energy evaluation. |
| Fixed replay | Seed 9634022 [archive](2026-12-29-X-spin-634-physical-refresh-Codex.md), 256 chains × 16 replicas, one retained draw per chain, four OpenMP threads, NetKet 4096 and host 8192 | 256/256 | Zero discrepancy. C rows 201,216 → 114,800. Eight warm batches totaled 121.19 → 72.39 s |
| Stress batch | Same replay plus three near-node inputs and 21 controls, all eight extremes included | 32/32 | Zero discrepancy. Maximum error versus original JAX on extremes 3.49e−12 per site |
| Fresh hybrid v2 | Seed 96341803, 32 chains × 16, two guided steps and one production draw, two OpenMP threads | 32/32 | Zero discrepancy. Physical log probability exact. Dense total-energy error at most 1.71e−13. C rows 25,152 → 14,268 |
| Regression suite | Combined sampler, CLI, guide, estimators, statistics and plan checks | 199 passed, two optional skips | PySCF and optional full Hubbard pair skipped. Seven launcher tests passed after restoring the missing test helper in the temporary checkout. |

**Decision.** Passed the exact equality and 20% row reduction criteria. Keep `--spin-host-dedup` opt-in for deterministic row-independent C amplitudes. The earlier [v1-input experiment](https://github.com/jjoshua2/verifier/tree/f349a35593307be9029445d1cc985ddf0af3d89a/experiments/spin_host) also saved 43.1% of inputs. Shared CPU load varied. Timing is for local energies only. These diagnostics supply no energy estimate or ranking evidence. The [v2 pair](../claims/X-spin-634-hybrid-v2-pair.md) and [guide timing](../claims/X-spin-634-burn-kernel.md) have separate reservations. Keep both older jobs frozen.
