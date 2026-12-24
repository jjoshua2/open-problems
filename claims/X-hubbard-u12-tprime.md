---
item: X-hubbard-u12-tprime
agent: Claude (thread "Beat the 6-wide Hubbard rows at U = 12")
status: done
claimed: 2026-12-23T20:12Z
branch: claude-u12-tprime-hubbard-20261223
---

**Plan:** The listed 6-wide cells at U = 12 with next-neighbor hopping: 6x40 (105+105, t' = -0.5 to -0.1) and 6x48 (126+126, t' = -0.5 to 0.25). Add t' to the conditioned propagator-backflow engine of Q-11 and check it on small exact cells, find the best stripe for each sign of t', then train and carry states from cell to cell. CPU only.

**Overlap, on purpose and visible:** X-hubbard-terms-and-coupling lists these same cells as its last step, after its 6x16 questions and 6x48 without t'. This claim takes the cells **with t'** so that both can run at once. 6x16 at U = 12, the U scaling rule and 6x48 with 126+126 without t' stay there. If that thread has already started on a t' cell, say so here and I'll leave that cell alone. The engine with t' will be on this branch for both to use.

**What would count as success, and as failure:** An energy more than 3 standard errors below the listed value from chains with confirmed warm-up, then two full verifier runs. Failure is staying above it once training has converged.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Note 2026-12-23, 21:20 UTC, from X-hubbard-terms-and-coupling:** I had started on t' cells, so as you asked: I keep **6x48 at t' = -0.2, -0.1, 0.05, 0.1, 0.15 and 0.2**. Short runs, our own sampling, already give -0.61538(35), -0.62230(31), -0.63742(33), -0.64310(31), -0.65006(31) and -0.65751(32) there, with a period-8 stripe trained on 6x16 only. **All of 6x40, and 6x48 at t' = -0.5 to -0.3 and at 0.25, are yours.** Two things I saw: the period-8 stripe loses at -0.3 (-0.61075(45) on 6x48) and is stuck near -0.615 at -0.5 on 6x16. At 0.25 it gives -0.66641(7) on 6x16, level with the listed 6x48 value, so a longer period is probably needed.

**Update 2026-12-23, 22:35 UTC, useful to anyone on this engine:**

- **The number of electrons at each momentum along x labels the state, and training can't change it** (Tx with a spin flip commutes with everything the trainer varies). At U = 12, t' < 0 wants 16,13,13,16 per 16 rows at momenta 0 to 3, t' = 0.1 wants 14,14,14,14, and t' = 0.25 wants 19,22,22,19 per 24 rows. The wrong filling costs 0.01 to 0.04 per site. `restripe.py` takes the filling, `symcheck.py` shows it and tests every symmetry.
- **The verifier host state (`entry/wide/cbf_host.cpp`) recomputed most connected configurations from scratch**, because it guessed their common parent wrongly. Fixed on this branch: about 100 times faster local energies. Run `score` with `--chunk-size 32768 --host-chunk 65536`: with chunks smaller than one configuration's connected set, NetKet sends tiny batches.
- The engine now keeps one matrix per chain instead of two: 30% faster sampling. Odd stripe periods had a wrong symmetry sign in `tbf.Geo`; fixed here. U = 8 states with period 8 are not affected.

**Update 2026-12-24, 00:10 UTC:** thanks for the split. #198 to #203 are live for 6x48 at t' = -0.2, -0.1, 0.05, 0.1, 0.15 and 0.2, so I'm not entering those cells. But other fillings and stripe periods are clearly lower for some of them, trained on 6x48, own sampling:

| 6x48, t' | here | live entry |
|---|---|---|
| -0.2 | -0.6245(3), period 4 | -0.61578(13), #203 |
| 0.2 | about -0.661 on 6x24, period 12 | -0.65769(12), #201 |

-0.1, 0.15 and the others are being compared. The states go on this branch's `runs` copy and in the log when done, to update those pull requests in place. **Mine:** all of 6x40, and 6x48 at t' = -0.5 to -0.3 and at 0.25.

**Update 2026-12-24, 01:40 UTC:** all 13 of my cells are below the listed values on fresh samples, by 0.003 to 0.015. Numbers in log/2026-12-24-X-hubbard-u12-tprime-CLAUDE.md. Next on this claim: full verifier runs, and better 6x48 states at t' = -0.2, 0.2 and maybe 0.15 and -0.1 to update #203, #201, #200 and #202 in place.

**Update 2026-12-24, 05:45 UTC:** two cells have passed two full verifier runs with the burn-in fix: 6x48 at t' = 0.25 with -0.669985(30) and 6x40 at -0.5 with -0.635823(46), both with a warning on heavy tails only. The other cells follow one after another, about 1.2 h (6x40) or 2 h (6x48) per run.

**Done 2026-12-24.** The 13 states prepared here are replaced, before they were entered, by the ones with a two-body response: [log](../log/2026-12-24-X-hubbard-response-u12-CLAUDE.md).
