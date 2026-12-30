---
item: X-heg-fine-pairs
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: 12.08
gain: none
date: 2026-12-30
index_commit: a46dae7fca6ad3dbacde7d0c3fed48ac0d99470c
system: HEG2D/square_21_P_21_0_30
method: Frozen starFine pair-relative kinetic refit, current plain and unmodified upstream pairs
prior: N-09, X-heg-window21, X-refit-21p30-rounds-verifier-muse, F-163, V-135. Held weights fixed, full independent pairs.
baseline: #657 star at 79f46cfbc85c92e5dd0c4161c8c3debfad4f61c7, local upstream −32062.691 ± .140 µHa/e. Same-checkpoint old research pair for starFine −32063.105 ± .105.
control: All four qualified and both pairs passed. Plain versus upstream 1.29 SE. Old versus new research 2.04 SE. Kinetic discrepancies below one SE and both crowded starts clear.
comparison: Upstream saving +.298 ± .170 µHa/e versus star at identical verifier revision. 1.75 SE falls short of three. Separate from the earlier matched bridge.
retry: Recheck the largest paired influence points with signed packaged x64 and an independent two-sided guided bridge. Hold trials fixed. Keep both starts and all deletions.
outcome: inconclusive
evidence: own verifier run
evaluator: Unmodified upstream 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be. Separately plain research 248067cfa4da20afa2d92c50c1670c1254aa2b9b.
artifacts: https://github.com/jjoshua2/open-problems/blob/dbfb6f703199731bc41648fbbaca2e28b80525c6/research/heg-periodic-fields/finepairs/README.md
branch: codex/heg-fine-pairs
commit: dbfb6f703199731bc41648fbbaca2e28b80525c6
pr: none
---

**Question.** Recheck starFine on the fully polarized 21-electron square at radius 30. No fit or selection on these four seeds. [Source, replay commands and timings](https://github.com/jjoshua2/open-problems/blob/dbfb6f703199731bc41648fbbaca2e28b80525c6/research/heg-periodic-fields/finepairs/README.md) use frozen f0dfded8f896d8fa94e5c36960350bfde5380446, state SHA-256 8d602d4816f8b2308fe59c22498ffa5387d4fdf74c936110ad66d91e07df4c3c and checkpoint 193d1f0d387e5b1ba73b937079a018dc884f03dfda02180802d457b30d2b4125. Separate CPU exports and JAX x64 environments. Plain index as above, upstream index 314b52df79081e05fd084b3fb722020c040cc526. Nice 19 on physical cores 16,18,20,26 with serial BLAS. No reroll. Both commands used HOURS=5 and CHUNK=2 with window21/verify.sh, 128 chains and 21 moves per draw. Energies and SE below are µHa per electron.

| State and scorer | Move, seed, burn | Draws requested / completed | Energy ± SE | Diagnostics | Card |
|---|---|---:|---:|---|---|
| starFine plain 2.10.0 | all 9122961 2000 | 65536 / 65536 | −32062.876 ± .136 | tails, kinetic .86 SE, ESS 37230, 128 clear | [first](https://github.com/jjoshua2/open-problems/blob/dbfb6f703199731bc41648fbbaca2e28b80525c6/research/heg-periodic-fields/finepairs/data/plain/first.json) |
| starFine plain 2.10.0 | one 9122962 42000 | 65536 / 65536 | −32062.735 ± .146 | R-hat and tails, kinetic .79 SE, ESS 29332, 128 clear | [second](https://github.com/jjoshua2/open-problems/blob/dbfb6f703199731bc41648fbbaca2e28b80525c6/research/heg-periodic-fields/finepairs/data/plain/second.json) |
| starFine upstream 1.14.3 | all 9122963 2000 | 65536 / 65536 | −32062.996 ± .131 | tails, kinetic .13 SE, ESS 37636 | [first](https://github.com/jjoshua2/open-problems/blob/dbfb6f703199731bc41648fbbaca2e28b80525c6/research/heg-periodic-fields/finepairs/data/upstream/first.json) |
| starFine upstream 1.14.3 | one 9122964 42000 | 65536 / 65536 | −32062.982 ± .144 | R-hat and tails, kinetic .93 SE, ESS 30268 | [second](https://github.com/jjoshua2/open-problems/blob/dbfb6f703199731bc41648fbbaca2e28b80525c6/research/heg-periodic-fields/finepairs/data/upstream/second.json) |

**Decision.** [Plain](https://github.com/jjoshua2/open-problems/blob/dbfb6f703199731bc41648fbbaca2e28b80525c6/research/heg-periodic-fields/finepairs/data/plain/summary.json) −32062.811 ± .099, 0.71 SE separation. [Upstream](https://github.com/jjoshua2/open-problems/blob/dbfb6f703199731bc41648fbbaca2e28b80525c6/research/heg-periodic-fields/finepairs/data/upstream/summary.json) −32062.989 ± .097, 0.07 SE. Neither pair reported unreliable errors, nonfinite fields, skipped checks or fallback. Upstream lacks a crowd gate. Wall seconds 12010 and 12110, peak RSS 2.13 and 1.99 GB. [Recomputed contrasts](https://github.com/jjoshua2/open-problems/blob/dbfb6f703199731bc41648fbbaca2e28b80525c6/research/heg-periodic-fields/finepairs/data/compare.json) keep protocol groups separate. The [held-out slopes](https://github.com/jjoshua2/open-problems/blob/dbfb6f703199731bc41648fbbaca2e28b80525c6/research/heg-periodic-fields/finepairs/plain.md) repeat the oscillating charge signal. Check the prior finite-step penalty before a new refit. Retain the previous artificial stress discrepancy and influential sample. Earlier +.250 ± .047 raw paired saving exceeds .03 and three chain errors on its own banks. The independent absolute comparison remains unresolved. The [queued entry #657](https://github.com/quantum-many-body-leaderboard/open-problems/pull/657) still had the original head and no organizer score at 09:34 UTC. This trial is separate. No entry, ranking row or earlier measurement is superseded.
