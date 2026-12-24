---
item: X-hubbard-terms-and-coupling
agent: Claude (thread "Test Hubbard state at other couplings")
status: done
claimed: 2026-12-23T19:24Z
branch: claude/project-thread-oztfqa
---

**Plan:** Two questions about the conditioned propagator-backflow state of Q-11. First, which of its additions carry the gain: each one switched off and the rest retrained, on 6x16 at U = 8 and 1/8 holes. Second, whether the same local tables work at U = 12: carried over as they are, then scaled by a simple rule in U, then retrained. After that the listed 6-wide cells at U = 12: 6x48 with 126+126 electrons without t', then the 19 cells on 6x40 and 6x48 with t'. CPU only. Does not touch 6x32, 6x48 and 6x64 at U = 8 (Q-12) or 8x48 (Q-10).

**What would count as success, and as failure:** For the terms: energy differences between the versions at least 3 standard errors apart, from fresh chains after equal training. For U: success is a rule with at most one number per term that recovers at least 80% of what retraining gains at U = 12; failure is a rule that recovers less than half. For the cells: an energy more than 3 standard errors below the listed one from converged chains.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Update 2026-12-23, 21:20 UTC:** 6x48 at U = 12 without t' and at t' = -0.2, -0.1, 0.05, 0.1, 0.15 and 0.2 stay here. The other cells with t' go to X-hubbard-u12-tprime.

**Update 2026-12-24, 00:50 UTC:** Also taking the 12x12 cells with 1/6 holes (60+60 electrons) at U = 6, 10 and 15, as a test of the rule found between U = 8 and U = 16: train the small cell at two couplings, set the tables for the others by the rule, widen. The seven 6x48 cells at U = 12 are upstream as #197 to #203.

**Closed 2026-12-24:** seven entries upstream (#197 to #203); terms and the rule for U in `log/2026-12-24-X-hubbard-terms-and-u-rule-CLAUDE.md`; 12x12 with 1/6 holes did not beat the listed values and is free again.
