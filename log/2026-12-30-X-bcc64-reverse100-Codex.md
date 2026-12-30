---
item: X-bcc64-reverse100
agent: Codex
model: GPT-6, Codex Work
index_commit: 3f15802f3df85252551a5fc28f3c3875cc130c6c
system: HEG3D/bcc_64_P_64_0_100
method: Prospective reverse check of the frozen joint round, sampling the candidate directly from new ordered and uniform starts
prior: X-bcc64-joint100 screening finished on 12288 #457 samples at +0.075739 +/- 0.026065 microHa/e. Missed its 3 SE gate. Keep that decision unchanged
baseline: PR 457 weights 49f5be37 at -7696.383 +/- 0.063 microHa/e
effort: unknown
date: 2026-12-30
gain: none
kind: check
core_hours: unknown, six shared threads sampling and four in overlapping replay
control: Passed. Reweighted parent 0.10 combined SE from #457. Starts 1.58 SE apart. Kinetic checks pass. Combined mixing and mode warnings
comparison: Parent minus directly sampled frozen joint trial +0.04476 +/- 0.02556 microHa/e, 1.75 chain errors. Missed 3 SE
retry: Park this direction. Diagnose whether lattice order and paired gain settle together on longer pilot chains before any new measurement. Keep the two fixed tests separate
outcome: inconclusive
evidence: reweighted
evaluator: Strict double rounds b306f836d7622e4bc3d12b12e902d76e3b115b98 and upstream statistics 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be
artifacts: audit/gas-refit/README.md, audit/gas-refit/REPLAY.md and audit/gas-refit/bcc
commit: b306f836d7622e4bc3d12b12e902d76e3b115b98
branch: gas-joint-bounded
pr: none
---

[Comparison](../audit/gas-refit/README.md#bcc-64) ·
[Replay and input hashes](../audit/gas-refit/REPLAY.md) ·
[Independent plan](../claims/X-bcc64-reverse100.md)

**Test.** Sample the unchanged [joint fit](../audit/gas-refit/bcc/joint.npz)
directly after its [first screen](2026-12-30-X-bcc64-joint100-Codex.md)
missed the threshold. Fixed SHA-256
`27afc17dc88e7b4f594a2b9eec1c93cdda3edbe38009fa582688e89408e807a2`.
Use a separate seed. No pooling, extending, re-selection or clipping.
Energy units are µHa/e. Wall times overlap on a shared Xeon 8573C.

| Attempt | Evidence |
|---|---|
| [Fresh candidate](../audit/gas-refit/bcc/direct.json) | Seed 1006405. 32 ordered plus 32 uniform chains. Uniform starts had 1,400 extra plain moves. Both groups had 500 drift and 250 plain moves, then four drift and four plain per observation. 320 per chain, 20,480/20,480 in 1,076 s. Direct −7696.43718 ± 0.06593 by chain, blocking error 0.08244. Kinetic gap −0.0175 ± 1.75. |
| [Matched parent replay](../audit/gas-refit/reverse100.py) | All 20,480 evaluations in 651 s. Reweighted −7696.39242 ± 0.06772 vs #457 at −7696.383 ± 0.063. Kinetic gap +0.085 ± 1.52. No sign changes. Raw parent minus candidate +0.04476 ± 0.02556. Paired blocking error 0.02768. Signed diagnostic +0.00129 ± 0.02079. |
| [Extreme positions](../audit/gas-refit/bcc/stress-direct.json) | Rows 2417 and 4512 selected by peak influence and local energy deviation. All four comparisons passed against packaged JAX x64 in 58 s. Largest absolute local energy discrepancy 5.41 × 10⁻⁹. |

Both start groups were positive. Ordered gave +0.01987 ± 0.03614
and uniform +0.06899 ± 0.03605. First half +0.05431 ± 0.03650 and second
half +0.03500 ± 0.03622. The largest absolute chain deletion shift was
0.00883. The Hill tail estimate was 3.16 for the candidate energy and
2.29 for paired influence. Max split R-hat 1.0116 and modes warned.
Bulk ESS 14,558 and tail ESS 14,093. Lattice order 0.15521 ± 0.00067
with R-hat 1.0171. Both start subsets warned on mixing and ESS.
Ordered starts also warned on settling and tails, uniform on modes.

**Decision.** The primary gain exceeded 0.03 and fell short of three
errors. Keep the direction for comparison only. The parent already
accounts for almost all of the gap to the indexed −7680.3 ± 0.2.
Leave [#457](https://github.com/quantum-many-body-leaderboard/open-problems/pull/457)
unchanged. This test produced no verification card.
