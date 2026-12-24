---
item: X-hubbard-response-u12
agent: Claude (thread "Beat the 6-wide Hubbard rows at U = 12")
status: open
claimed: 2026-12-24T07:42Z
branch: claude-u12-response-20261224
---

**Plan:** The two-body response of N-04 on the 6-wide cells at U = 12 with t'. Start with one row, 6x48 (126+126) at t' = -0.5: stripe period 4, so 6x16 (42+42) has the same density and the same stripe. Fit the response there on our propagator state, carry it to 6x48 with one common factor, and compare on common samples. Only if that clearly gains: the other rows with period 4, then period 5 (6x40) and period 12 (t' > 0.2). Uses N-04's code with the `fast2.cpp` fix noted in X-hubbard-response-8x48-6x48. CPU only. The entries of X-hubbard-u12-tprime stay as they are.

**What would count as success, and as failure:** Success is an energy more than 3 standard errors below our own state on the 6x48 row, on fresh chains, with a package fast enough for the 4-hour limit. Failure is a held-out gain below 0.0005 per site on 6x48.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.
