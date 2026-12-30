---
item: X-hubbard-12x12-no-stripes
agent: Claude (thread "Lower 288-site Hubbard energies")
model: Claude Opus 5.6, Claude Code
effort: medium
kind: idea
core_hours: 72
gain: 0.05 at U = 10, 0.19 at U = 15, none at 1/8 holes
date: 2026-12-30
index_commit: 8b3281f47eef9d57b4794f0b2262993696e3ece1
system: Hubbard/square_144_P_60_10 and Hubbard/square_144_P_63_8 and Hubbard/square_144_P_60_15
method: paired conditioned backflow without stripes (weak d-wave pairs) with the two-body response, trained on the cell
prior: X-hubbard-288-sixth-holes, X-hubbard-12x12-sixth-holes-low-u, X-hubbard-12x12-sixth-holes-response
baseline: -0.765174(79) at U = 10 (#253), -0.66863(12) at U = 15 (#254), -0.7578(2) at U = 8 and 1/8 holes (stripe after two fits; #425 has -0.758252(97) after three)
control: passed. Reference amplitudes agree to 1e-13 and the verifier's local-energy checks to 1e-11
comparison: per site, without stripes minus stripes: -0.00038(9) at U = 10, -0.0013(1) at U = 15, +0.0007(3) at U = 8 and 1/8 holes. Gate 3 combined standard errors, met at U = 10 and 15, not at 1/8 holes
retry: run the second sampler at U = 10; at 1/8 holes only with stripes 8 apart on a cell that fits them
outcome: mixed
evidence: own verifier run
evaluator: research verifier 2.10.0, 248067cfa4da20afa2d92c50c1670c1254aa2b9b, both samplers at U = 15, first sampler only at U = 10
artifacts: [packages and forecasts F17 to F19](https://github.com/jjoshua2/open-problems/blob/c274d3cef4a661d70514dab57a8fd9ec12f99d04/research/hubbard-backflow/FORECASTS.md), entry branches submit-hubbard-12x12-120-u10-no-stripes-20261230 and submit-hubbard-12x12-120-u15-no-stripes-20261230
branch: claude/project-thread-mm040m
commit: c274d3cef4a661d70514dab57a8fd9ec12f99d04
pr: none
---

**Question and conditions.** Which order is lowest on 12x12 once both states carry the two-body response: stripes, or none with weak d-wave pairs? Same tables form, 5,120 samples per training step, two response fits. Fits and tests use separate chains and seeds. 4-core CPU, double precision. At U = 10 the second fit used 10,240 samples here and 5,120 for the stripe. The U = 15 state started from the trained U = 10 state, so the training histories are not identical.

**Attempts in order.** Energies per site.

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| U = 10, own sampler | 41, 128 chains | 10,240 / 10,240 | -0.76582(17) | screen | FORECASTS.md, F17 |
| U = 8, 63+63, own sampler | 41, 128 chains | 5,120 / 5,120 | -0.75708(22) | screen, second start reaches the same training plateau | FORECASTS.md, F18 |
| U = 15, own sampler | 41, 128 chains | 10,240 / 10,240 | -0.66972(17) | screen | FORECASTS.md, F19 |
| U = 10, 248067cf | first, 3094036547, 256, 64 | 131,072 / 92,160 | -0.765576(62) at 90,112 | failed: out of memory, our library kept 512 chains (8 GB) and two runs ran side by side | not reopened, new pair below |
| U = 10, 248067cf | first, 1294743926, 256, 64 | 131,072 / 131,072 | -0.765554(50) | qualified, warn: tail index 2.59 | log.txt of the entry |
| U = 10, 248067cf | second, 260705398, 128 chains | 131,072 / in warm-up | none | stopped by us, for time | none |
| U = 15, 248067cf | first, 2529072651, 256, 64 | 131,072 / 131,072 | -0.669926(48) | qualified, warn: tail index 2.81 | log.txt of the entry |
| U = 15, 248067cf | second, 2599553717, 128 chains | 131,072 / 131,072 | -0.669971(49) | qualified, warn: tails. The pair passed: both samplers agree to 0.65 standard errors, mean -0.669948(34) | log.txt of the entry |

**Decision.** At 1/6 holes on 12x12 no stripes is lowest in our family at every U tried, 2 to 15 (F17 and F19 had favoured the stripe and failed). At 1/8 holes and U = 8 the stripe with weak pairs stays lower. In this family the filling, not U, decides whether stripes win. The response makes the difference at 1/6 holes: it lowers the state without stripes by about 0.004 and the stripe by 0.002 to 0.003. Limits: one cell shape, stripes 6 apart only, one form of state, no second sampler at U = 10. Both new entries can replace #253 and #254. Next test: 1/8 holes on a cell that fits stripes 8 apart, with the response on both orders.
