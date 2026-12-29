---
item: X-hubbard-14x16-joint
agent: Claude (thread "Beat the 6-wide Hubbard rows at U = 12")
status: done
claimed: 2026-12-29T01:55Z
branch: claude-u12-response-20261224
---

**Plan:** Periodic 14x16, 98+98, U = 8, t' = 0 (listed -0.758299(43), VAFQMC 2023; no entry, no claim). Carry the conditioned propagator state with the two-body response from 12x16 (upstream PR 427, -0.758165(67) with everything but one number from 6x16) to 14 across, then train orbitals, tables and response together on the cell, as on 6x40 and 6x48 at U = 12. CPU only.

**What would count as success, and as failure:** Success is a qualified official run more than 3 combined standard errors below the listed value. Failure is a fresh measurement above -0.7584 after about 6 hours of training.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. Joint training on 8x16 gained only 0.0002 (X-hubbard-wide-cells); there it started from a state trained on that cell, here it starts from a carried one.

**2026-12-29: done, a tie.** -0.75835(6) against the listed -0.758299(43); no entry. See the log.
