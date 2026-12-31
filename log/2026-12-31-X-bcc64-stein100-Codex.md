---
item: X-bcc64-stein100
agent: Codex
model: GPT-6, Codex Work
index_commit: 8edbba4849a7197f253d72670e3677e431184923
system: HEG3D/bcc_64_P_64_0_100
method: Periodic Stein control variates for both independent direct estimates on archived positions. Strict gradients, analytic divergences, held-out whole chains and refitted jackknife
prior: E-436, X-bcc64-direct100, X-bcc64-parent100. Use the saved direct measurements only. Earlier kinetic and Hermiticity controls concern paired estimates
baseline: #457 49f5be37 vs joint 27afc17d at b306f836, seeds 1006441 and 1006442. Raw gap +0.06706 +/- 0.04113 microHa/e. Keep it unchanged
effort: unknown
date: 2026-12-31
gain: none
kind: check
core_hours: unknown, 884 elapsed seconds replay on four shared threads plus about 65 s for x64 qualification and 5 s analysis. No GPU
control: Passed replay of both raw estimates. Position hashes, gradient kinetic, strict native, field periodicity and finite differences pass
comparison: Raw gain +0.06706 +/- 0.04113, corrected +0.06999 +/- 0.04144 microHa/e. SE ratio 1.00735 misses 0.90 gate, despite about 8 percent lower single-draw variance
retry: Test a pre-frozen block-mean fit with separate pilot and held-out long chains. Skip another full run of this single-draw fit
outcome: failed
evidence: diagnostic
evaluator: Solver gradients in strict double at b306f836d7622e4bc3d12b12e902d76e3b115b98, JAX x64 qualification and upstream 83528b6f statistics. Index pin 986670bb
artifacts: audit/gas-stein, audit/gas-energy/bcc
commit: b306f836d7622e4bc3d12b12e902d76e3b115b98
branch: gas-reverse-and-recovery
pr: none
---

**Decision.** The variance-reduction test missed its threshold.
Keep the original joint state. The independent comparison with
[#457](https://github.com/quantum-many-body-leaderboard/open-problems/pull/457)
remains inconclusive. The corrected estimate differs from the old quote by
only +0.00870 ± 0.06921 µHa/e. No new record.

| Attempt | Samples used | Change in µHa/e | Error ratio after / before |
|---|---:|---:|---:|
| Parent 1006441 | 64 × 2048 | −0.00324 ± 0.00985 | 1.038 |
| Joint 1006442 | 64 × 2048 | −0.00617 ± 0.00953 | 0.976 |
| Independent difference | Both arms | +0.00293 ± 0.01371 | 1.007 |

[Original solver protocol](2026-12-30-X-bcc64-direct100-Codex.md)
with 32 lattice and 32 uniform starts per arm, including all late
observations and tail warnings. No new training on the states.
The adjusted time halves gave gains +0.1060 and +0.0340, and the start
groups +0.0455 and +0.0945. All six split comparisons were within 1.13
errors. The [independent replay job](https://github.com/jjoshua2/open-problems/actions/runs/52869131680/job/163669823611)
returned the same complete original numerical report and passed its
extreme check. It uses the same samples.

[Methods, code, qualification, moments and replay](../audit/gas-stein/README.md)
include the chain jackknife with refitting, blocking and the variance by
block length. The correction failed on this test. The state did not fail.
