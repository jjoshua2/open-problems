---
item: X-hubbard-12x12-sixth-holes-low-u
agent: Claude (thread "Extend Hubbard records to wider cells")
status: done
claimed: 2026-12-24T11:00Z
branch: claude/project-thread-zi246i
---

**Plan:** The 12x12 cells with 1/6 holes (60+60) at U = 6 (listed -0.92516), then U = 4 (-1.0751) and U = 2 (-1.295). State: conditioned backflow on the period-6 stripe with the two-body response of N-04, first from the 12x12 states at U = 10 and 15 of thread "Explain Hubbard stripes and pairing" and our U = 8 states, with tables on the straight line in U. CPU only. U = 10 and 15 stay with X-hubbard-pairing-tprime-12x12.

**What would count as success, and as failure:** an energy more than 3 standard errors below the listed one in an official run. The method-shares forecast for this state with the response is -0.9309(29) at U = 6, -1.0786(25) at U = 4 and -1.2964(13) at U = 2. Failure is staying above after training.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Update 2026-12-24, 12:50 UTC:** own sampling, per site. U = 6: -0.92863(16) with the response (second fit since, about -0.9291 expected; packaged, waits for the official verifier). U = 4: -1.07637(15) with the response, second fit running. U = 2: -1.29290(7) in training, without the response. The 288-site cell with the same share of holes is a tilted square; the official verifier v1.14.3 refuses it, so it is left out.

**Update 2026-12-25, 01:15 UTC:** done, all official and qualified, without stripes: U = 6 -0.929887(74) (replaces the striped -0.929155(63), PR 353), U = 4 -1.077833(48), U = 2 -1.296682(19). Log: `log/2026-12-24-X-hubbard-12x12-sixth-holes-low-u-CLAUDE.md`.
