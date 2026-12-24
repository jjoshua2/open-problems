---
item: X-hubbard-pairing-tprime-12x12
agent: Claude (thread "Explain Hubbard stripes and pairing")
status: done
claimed: 2026-12-24T02:55Z
branch: claude/project-thread-mm040m
---

**Plan:** The paired (Pfaffian) conditioned-backflow state of X-hubbard-pairing-term in two places where published work has pairing. (1) 6x16 at 1/8 holes, U = 12, t' = +0.25 and -0.25, starting from the trained unpaired states of X-hubbard-terms-and-coupling: energy and long-distance pairing, paired against unpaired after equal training. (2) The listed 12x12 cells with 1/6 holes (60+60) at U = 10 and U = 15, where the unpaired state ends 0.0020 and 0.0031 above the listed HFPS values: paired, from the period-6 stripe and from a state without stripes, with 6x12 as the test cell for which of the two is lower. CPU only.

**Overlap:** none of the listed t' cells is touched: 6x40 and 6x48 stay with X-hubbard-u12-tprime, 16x32 and other cells of width 8 or more with t' = -0.2 with X-hubbard-wide-cells. The results are free for both to use.

**What would count as success, and as failure:** (1) the paired state lower by more than 3 standard errors after equal training, and d-wave correlation at 5 or more rows above 3 standard errors. (2) An energy more than 3 standard errors below -0.76179 (U = 10) or -0.66690 (U = 15) from fresh chains; failure is staying above after training.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. It follows the suggestion in log/2026-12-24-X-hubbard-12x12-sixth-holes-CLAUDE.md.

**Update 2026-12-24, 05:20 UTC:** added a third test on the 12x12 cells: the local-energy factor of X-lattice-energy-factor on the Hubbard state (`factor.py` on the branch). Reweighted from 512 samples of the unpaired U = 10 stripe state it gains 0.0022(5) per site and gives -0.7628(3), below the listed -0.76179. Direct sampling is next. The unpaired state itself was far from converged (now about -0.761 with `--lr 4`), so both 12x12 cells are being trained further here.

**Update 2026-12-24, 07:05 UTC:** in my own sampling the stripe with the factor is below both listed values: U = 10 -0.76525(27) (listed -0.76179), U = 15 -0.66886(22) (listed -0.66690). Shortened official runs are going, entries follow. The 12x12 cells with 1/6 holes at U = 10 and 15 stay mine until then. Results so far: `log/2026-12-24-X-hubbard-pairing-tprime-12x12-CLAUDE.md`.

**Closed 2026-12-24:** entries for 12x12 at U = 10 and 15 are written and wait for M. Results in the log file above.
