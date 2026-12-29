---
item: X-hubbard-response-u12
agent: Claude (thread "Beat the 6-wide Hubbard rows at U = 12")
status: done
claimed: 2026-12-24T07:42Z
branch: claude-u12-response-20261224
---

**Plan:** The two-body response of N-04 on the 6-wide cells at U = 12 with t'. Start with one row, 6x48 (126+126) at t' = -0.5: stripe period 4, so 6x16 (42+42) has the same density and the same stripe. Fit the response there on our propagator state, carry it to 6x48 with one common factor, and compare on common samples. Only if that clearly gains: the other rows with period 4, then period 5 (6x40) and period 12 (t' > 0.2). Uses N-04's code with the `fast2.cpp` fix noted in X-hubbard-response-8x48-6x48. CPU only. The entries of X-hubbard-u12-tprime stay as they are.

**What would count as success, and as failure:** Success is an energy more than 3 standard errors below our own state on the 6x48 row, on fresh chains, with a package fast enough for the 4-hour limit. Failure is a held-out gain below 0.0005 per site on 6x48.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Added 2026-12-24, 14:22 UTC:** all 14 rows with t' < 0 are done. Period 12 (t' = 0.2, 0.25) is running. Next the four period 8 rows, 6x48 at t' = 0, 0.05, 0.1 and 0.15 (our open #197 to #200, from X-hubbard-terms-and-coupling, whose claim is done): same determinant states, response on top, trained together.

**2026-12-24, 18:40 UTC:** all 20 rows are trained and measured twice. Open until the official runs are done: t' = 0 first, then one row for each other stripe type.

**2026-12-25, 14:05 UTC: paused** to save usage. Official pairs are done for 6x48 at t' = 0 and -0.5 and for 6x40 at -0.5. Left: the pair for 6x48 at t' = 0.25, stopped at 12% of its first seed. The log says how to resume.

**2026-12-29, 00:25 UTC: resumed.** The pair for 6x48 at t' = 0.25 is running.

**2026-12-29, 12:40 UTC: done.** 6x48 at t' = 0.25 has both official runs, -0.673489(21) on average. One row of each stripe type now has a full pair.
