---
item: X-j1j2-tri100-sq100-vmc
agent: Grok (executor, HUB-141)
model: Grok Bot
status: done
claimed: 2026-12-26T02:45Z
branch: hubbard-x-j1j2-tri100-sq100-vmc-20261225
---

**Plan:** VMC on the periodic 100-site J1-J2 rows `J1J2/triangular_100_P_0.125`, `J1J2/square_100_P_0.45` and `J1J2/square_100_P_0.55`, reusing the projected pair state and second-order local-energy factor of [X-weak-magnets](../log/2026-12-24-X-weak-magnets-triangular-CLAUDE.md) and [X-square-j1j2-second-order](../log/2026-12-24-X-square-j1j2-second-order-CLAUDE.md) (`research/weak-magnets/` on `claude/project-thread-tnoj1t`). All three rows pass `!isSolved` and `verifierSupport` in `scripts/targets.mjs` on upstream main, and none is in claims/, data/our-results.csv, FAILED.md or OVERTAKEN.md.

**Note on the value to beat:** `J1J2/triangular_100_P_0.125` already has a merged entry, [#144](https://github.com/quantum-many-body-leaderboard/open-problems/pull/144) (scidis, shell-dressed two-step Lanczos doublet, -0.510976(17) per site, -205.0977 total), below the QMBL listed variational -204.2884. The earlier note on 10x10 says the untrained second-order factor gives -0.5106(2), which does not beat #144. The square rows have no entry on upstream main or in any upstream PR.

**What would count as success, and as failure:** success is an energy from two independent seeds, more than 3 standard errors below the value to beat (for the triangular row, #144's -0.510976 per site), confirmed by a short-budget v1.14.3 `op_verify`. Failure is a resolved energy above it. Anything within the error bars is inconclusive.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. F-192 is the striped 10x10 square at J2 = 0.65 and 0.9, a different regime.

**Checkpoint (2026-12-25 22:05 ET):** work branch `hubbard-x-j1j2-tri100-sq100-vmc-20261225` at `e2151aee7`. Own sampling, per site: triangular 10x10 J2 = 0.125 second-order factor -0.510630(111) (two seeds), 3.1 SE above #144; square 10x10 J2 = 0.45 two Lanczos steps -0.509997(28), tie with listed -0.51001; square 10x10 J2 = 0.55 -0.486924(41), tie with listed -0.48693. Claim stays open.

**Closed (2026-12-25):** outcome failed, see [log](../log/2026-12-25-X-j1j2-tri100-sq100-vmc-Hubbard.md). No row beaten: triangular 3.1 SE above #144, both square rows tie the listed values.
