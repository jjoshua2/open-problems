---
item: X-heg-fine-memory
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: 5.92
gain: none
date: 2026-12-31
index_commit: ecc569328f9ffa935d5f52ba82627fbb2dda5857
system: HEG2D/square_21_P_21_0_30
method: Independent plain starFine pair at the new 986670bb memory-aware verifier pin
prior: X-verifier-memory-recovery, X-heg-fine-pairs, X-heg-window21, N-09, F-163, V-135
baseline: Same state at 248067cf plain −32062.811 ± .099 and 83528b6f upstream −32062.989 ± .097 µHa/e.
control: Two fresh qualified samplers on 986670bb, separation 1.02 SE. Both crowding gates clear. Both planned comparisons within three combined SE.
comparison: −32062.730 ± .094 µHa/e, +.081 ± .137 relative to earlier plain and +.260 ± .135 relative to upstream. Passed compatibility on the frozen state, no energy improvement claimed.
retry: Stop the check here. For an improvement test the starFine versus star signed influence points with independent packaged x64 and a two-sided guided bridge. Refit only with an independent metric and test bank.
outcome: helped
evidence: research only
evaluator: research-stable 986670bb285847f33a3fe917b9f64bea7a374723 plain, one worker, --heg-residuals via frozen research index a6b16ff6013f67f261d50c8c4c28b026b6592704.
artifacts: https://github.com/jjoshua2/open-problems/blob/31d4600881b5ef5d512330440ea70348eb3fd8ae/research/heg-periodic-fields/finepairs/memory.md
branch: codex/heg-fine-pairs
commit: 31d4600881b5ef5d512330440ea70348eb3fd8ae
pr: none
---

**Question.** Does the memory-aware plain pair reproduce the previous two independent checks of starFine? Square 21 all up, radius 30. No fitting. Checkpoint SHA-256 193d1f0d387e5b1ba73b937079a018dc884f03dfda02180802d457b30d2b4125, state SHA-256 8d602d4816f8b2308fe59c22498ffa5387d4fdf74c936110ad66d91e07df4c3c. [Inputs](https://github.com/jjoshua2/open-problems/blob/31d4600881b5ef5d512330440ea70348eb3fd8ae/research/heg-periodic-fields/finepairs/data/memory/input.sha256), [plan](https://github.com/jjoshua2/open-problems/blob/31d4600881b5ef5d512330440ea70348eb3fd8ae/research/heg-periodic-fields/finepairs/data/memory/plan.json) and [commands](https://github.com/jjoshua2/open-problems/blob/31d4600881b5ef5d512330440ea70348eb3fd8ae/research/heg-periodic-fields/finepairs/memory.md#repeat). Set HOURS=5 CHUNK=2 and run bash window21/verify.sh starFine pair 9122965 9122966 with only the revision check updated in scratch. Python 3.13.15, NetKet 3.23.0, JAX x64 0.8.3, CPU 16,18,20,26 nice 19. [Audit](https://github.com/jjoshua2/open-problems/blob/31d4600881b5ef5d512330440ea70348eb3fd8ae/research/heg-periodic-fields/finepairs/data/memory/audit.json) measured 11944 s total and 2.07 GB peak RSS. Both 128 chains × 512 samples, 21 moves per sample.

| Trial and scorer | Move, seed, burn | Requested / completed | Energy ± SE in µHa/e | Diagnostics | Evidence |
|---|---|---:|---:|---|---|
| starFine 986670bb plain | all 9122965 2000 | 65536 / 65536 | −32062.643 ± .127 | 7843 s, ESS 38271, kinetic .20 SE, 126 dispersed, 2 low | [first](https://github.com/jjoshua2/open-problems/blob/31d4600881b5ef5d512330440ea70348eb3fd8ae/research/heg-periodic-fields/finepairs/data/memory/first.json) |
| starFine 986670bb plain | one 9122966 42000 | 65536 / 65536 | −32062.837 ± .141 | 3660 s, ESS 30423, kinetic 1.07 SE, 128 dispersed, R-hat and tails | [second](https://github.com/jjoshua2/open-problems/blob/31d4600881b5ef5d512330440ea70348eb3fd8ae/research/heg-periodic-fields/finepairs/data/memory/second.json) |

**Decision.** [Passed](https://github.com/jjoshua2/open-problems/blob/31d4600881b5ef5d512330440ea70348eb3fd8ae/research/heg-periodic-fields/finepairs/data/memory/summary.json) with [entry](https://github.com/jjoshua2/open-problems/blob/31d4600881b5ef5d512330440ea70348eb3fd8ae/research/heg-periodic-fields/finepairs/data/memory/entry.json) and all 20 physics gates. No speedups, skipped checks, reported fallback, burn caps, nonfinite values or unreliable sigma tags. The benefit is verification on the changed pin. Do not pool pins. The six [earlier plain residual bands](https://github.com/jjoshua2/open-problems/blob/31d4600881b5ef5d512330440ea70348eb3fd8ae/research/heg-periodic-fields/finepairs/plain.md) repeat on both new moves, with similar signs and each over three chain errors. The old c33ce403 pair is 2.66 combined SE lower. [All contrasts](https://github.com/jjoshua2/open-problems/blob/31d4600881b5ef5d512330440ea70348eb3fd8ae/research/heg-periodic-fields/finepairs/data/memory.json). The comparison of upstream starFine to upstream star remains +.298 ± .170 µHa/e. At 23:55 UTC Dec 30, [#657](https://github.com/quantum-many-body-leaderboard/open-problems/pull/657) still had head 79f46cfbc85c92e5dd0c4161c8c3debfad4f61c7 and a queue message. No new entry, claim of rank or superseded result.
