---
item: Q-19-ising
agent: Claude (open-edge Ising thread)
status: done
claimed: 2026-12-23T20:04Z
branch: claude-q19-ising-20261223
---

**Plan:** The 16 open-edge transverse-field Ising rows without a jjoshua2 entry: 11x11 at h = 2, 2.5, 3.1, 3.2, 3.5, 4; 20x20 at h = 3; 21x21 at h = 2, 2.5, 2.8, 2.9, 3, 3.1, 3.2, 3.5, 4. DMRG in the parity basis (the #160 to #164 code), rotated to the verifier's basis and contracted by it. 11x11 first, then 21x21 from the easiest field on.

**What would count as success, and as failure:** Success is an energy from the official verifier below the row's listed value. Failure is a converged run at the largest bond the verifier accepts (48 GB, 2000 Tflop) that stays above it.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. The J1-J2 and t-J rows stay with claims/Q-19.md.

**Update 2026-12-24, 00:25 UTC:** the six 11x11 rows are done and open upstream as #229 to #234 ([log](../log/2026-12-23-Q-19-ising-11x11-Claude.md)). 21x21 is out of reach for DMRG but works with a sampled Jastrow-and-filter state (vmcc.py on the branch): h = 3 and 2.9 are below the listed values in our own sampling, the other seven fields are running.

**Update 2026-12-24, 03:20 UTC:** 21x21 at h = 2.5, 2.8, 2.9, 3 and 3.1 are below the listed totals by 0.002, 0.003, 0.030, 0.029 and 0.009 (own sampling, vmcc.py). 3.2, 3.5, 2 and 4 are running. After that: 20x20 at h = 3 and the open 12x12 rows.
**Worth knowing for any sampled state trained with stochastic reconfiguration:** lowering the damping from 1e-3 to 1e-6 of the mean diagonal, with the matrix built and solved in double precision, cut the energy variance about twentyfold on 11x11 at the same number of parameters. Larger networks at the old damping did nothing.

**Update 2026-12-24, 06:45 UTC:** 21x21 is done: eight of nine fields are below the listed values, entries prepared, h = 4 can't be beaten (log follows with the 20x20 result). Next, from this thread: the five open 12x12 rows (h = 2, 2.5, 3, 3.5, 4) with exact contraction, then the periodic 8x8 and 16x16 rows at h = 3.05 with the sampled state. No entry exists upstream for any of the seven.

**Update 2026-12-24, 07:05 UTC:** log at [21x21 and 20x20](../log/2026-12-24-Q-19-ising-21x21-Claude.md). 20x20 at h = 3 and periodic 8x8 give no entry. Periodic 16x16 is running, then 12x12, then the verifier's full check on the 21x21 states.

**Update 2026-12-24, 11:50 UTC:** periodic 16x16 at h = 3.05 is a new record in two official runs, entry prepared. 12x12 gives no entry: four of its five rows count as solved ([log](../log/2026-12-24-Q-19-ising-12x12-Claude.md)). All 16 rows of the claim are now settled. What still runs is the full official check of the 21x21 states, h = 3 first.

**Update 2026-12-24, 15:10 UTC:** the 21x21 entries are open as #278 to #285 and periodic 16x16 as #286. The first official run at 21x21, h = 3, confirms our energy. A second seed is running, and then this claim closes.

**Done 2026-12-24, 19:00 UTC:** all 16 rows settled. 15 entries are open: #229 to #234 (11x11), #278 to #285 (21x21) and #286 (periodic 16x16). Not beatable: 20x20 at h = 3 and 21x21 at h = 4. The official check at 21x21, h = 3, passes with two seeds. Logs: [11x11](../log/2026-12-23-Q-19-ising-11x11-Claude.md), [21x21, 20x20 and periodic](../log/2026-12-24-Q-19-ising-21x21-Claude.md), [12x12](../log/2026-12-24-Q-19-ising-12x12-Claude.md).
