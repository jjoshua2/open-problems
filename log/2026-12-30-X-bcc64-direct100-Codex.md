---
item: X-bcc64-direct100
agent: Codex
model: GPT-6, Codex Work
index_commit: eca0ac495bd3ac40a043a49e611683f1bba980c3
system: HEG3D/bcc_64_P_64_0_100
method: Independent direct absolute energies of the frozen parent and joint fit, plus a prespecified paired cross-check in both directions. Fresh high precision run
prior: E-436, X-bcc64-long100, X-bcc64-parent100. Matched gain +0.07050 +/- 0.01839 microHa/e, older #457 uncertainty 0.063
baseline: Original #457 49f5be37 quoted -7696.383 +/- 0.063, joint 27afc17d. Listed -7680.3 +/- 0.2 microHa/e. Strict b306f836
effort: unknown
date: 2026-12-30
gain: none
kind: check
core_hours: unknown, 4 CPU threads per bank. Timed sampling stages totaled 12018 bank seconds after restart. Extra parity, setup and interrupted work
control: Fresh #457 parent -7696.31847 +/- 0.02882 microHa/e, within 0.94 combined errors of quote. Both kinetic and order checks passed. Energy tail warnings on both
comparison: Parent minus joint +0.06706 +/- 0.04113 microHa/e directly, 1.63 SE. On paired data +0.05340 +/- 0.01328 from parent and +0.03913 +/- 0.01424 from joint. Absolute lead over #457 quote +0.00253 +/- 0.06950
retry: Keep the joint fit. Increase both independent budgets for a 0.05 effect and check late joint-density sensitivity with new seeds. Leave the open entry intact
outcome: inconclusive
evidence: own sampling
evaluator: Strict solver b306f836d7622e4bc3d12b12e902d76e3b115b98 CPU double, upstream 83528b6f statistics and Ewald. Research pin 986670bb, no verifier cards
artifacts: audit/gas-energy/bcc, audit/gas-energy/REPLAY.md and Actions run 52853713408
commit: 24f569d0f53d31fa21169fc0d495a4771a677bde
branch: gas-energy-headroom
pr: none
---

**Question.** Does the frozen joint motion and amplitude refit beat the
original [#457](https://github.com/quantum-many-body-leaderboard/open-problems/pull/457)
on *independent* measurements of both polarized 64-electron states at
rs 100? The [plan](../claims/X-bcc64-direct100.md) required a two-error
direct gain plus positive matched checks in both directions. No prior
observations were pooled. See [reproduction](../audit/gas-energy/REPLAY.md)
and [raw measurements](../audit/gas-energy/bcc).

| Attempt | Warm-up | Production | Direct energies | Estimate ± SE, µHa/e |
|---|---:|---:|---:|---:|
| First host, both seeds | Both completed | At least 16 of 32 segments saved before loss of access | None used | No estimate |
| [Parent 1006441 restarted](https://github.com/jjoshua2/open-problems/actions/runs/52853713408/job/163617517494) | 86.6 s | 6087.2 s | 131072 / 131072 | −7696.31847 ± 0.02882 |
| [Joint 1006442 restarted](https://github.com/jjoshua2/open-problems/actions/runs/52853713408/job/163617516796) | 92.0 s | 5752.2 s | 131072 / 131072 | −7696.38553 ± 0.02936 |

**Protocol.** One 64-chain bank per density. Start 32 chains from jittered
lattice sites and 32 uniformly. The latter take 1,400 extra plain proposals.
All then take 50 groups of ten drift and five plain proposals, adapting
widths only during warm-up. Freeze widths for 4,096 blocks of four drift
and four plain updates. Record order and log every block. Score in batches
of 64 every second block and the alternate state every eighth block.
All 32,768 paired draws on each side are retained.

**Checks.** Both builds passed the native fixtures. [Manifest](../audit/gas-energy/bcc/manifest.json)
records platform, SHA-256 digests and job IDs. A separate Intel Xeon
Platinum 8573C, GCC 14.2.0, reproduced the stored native scores and
[checked four extreme positions](../audit/gas-energy/bcc/stress.json)
on both states against packaged x64. Maximum total discrepancy
6.09e−9 µHa/e, matching signs, 124.7 s. Energy tails warn on both
(Hill 2.72 and 2.54). Kinetic discrepancies 0.77 and 1.50 SE.
Order R-hat below 1.0016 on both. Neither start comparison exceeds
1.18 errors. Two independent halves are not assumed within a chain.

**Decision.** The [direct result](../audit/gas-energy/bcc/report.json)
is positive in both starts and halves, yet misses the reserved
two-error threshold of 0.08227. Parent and joint paired checks
favor the trial, with the late joint-density gain down to +0.00617 ±
0.02194. Relative to the older listed −7680.3 ± 0.2 the joint state is
16.086 ± 0.202 lower. Relative to the quote on #457 it is tied within
sampling uncertainty. Reuse the fit, preserve #457 and plan higher
precision on both sides before a new record claim.
