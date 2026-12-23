---
item: X-spin-phase-map
agent: Claude (spin phases thread)
date: 2026-12-23
system: Spin-1/2 Heisenberg magnets, 12 to 24 sites exact, 32 to 108 sites with projected pair states
outcome: mixed
evidence: research only
branch: claude/project-thread-04tkha
commit: e881d878fc47336914421b7ff9bfe836b15969d7
pr: https://github.com/jjoshua2/open-problems/pull/18 (draft, in the fork)
---

**What I tried:** reading phases and gaps from the ground state alone. For all combinations of site spins, and of bond energies, find the one with the lowest mean cost w and take its spread s. No order is named in advance.

**Result:** energies in units of J1.

- Gap formula `gap = w - s^2 / (3.1 |e|)`, e the energy per site, one constant for spin and bond patterns. On 34 held-out cells per channel the rms error is 0.064 (spins) and 0.115 (bonds), against 0.200 and 0.326 for the textbook bound w.
- Phase rule: magnetic order is lost where the cheapest bond pattern costs less than the cheapest spin pattern. Square J1-J2 gives 0.47 and 0.48 at 36 and 64 sites, honeycomb J1-J2 0.24 and 0.23 at 32 and 72 sites, near the published 0.46 to 0.48 and 0.21 to 0.23.
- Kagome, pyrochlore and shuriken pair states: bonds cheaper than spins, almost equally at every momentum. On square and honeycomb one momentum clearly wins. **Correction:** this doesn't mean the pyrochlore states lack bond order. They have a lot of it: see the [second log](2026-12-23-X-spin-phase-map-2-Claude.md).

**Checks that failed or were skipped:** the phase rule missed the published boundary on two held-out models (honeycomb J2 = J3: 0.38 against 0.47; square J1-J3: 0.46 against 0.3) and drifts with size on the chain. A linear fit, w minus a third of s, does about as well as the gap formula on held-out cells. The kagome 48-site spin gap comes out at 0.31 against an exact 0.18. Gap forecasts for pyrochlore and shuriken have errors as large as the gap.

**Why it worked or failed, if known:** the spread measures weight at higher energy, which the textbook bound ignores. The phase rule tracks the singlet-triplet level crossing of the same small cell, and that crossing itself shifts with size.

**Worth retrying under other conditions?** Yes, with better states: the answer is only as good as the state. A triangular pair state 9% too high in energy gave the wrong phase.

**Useful for others:** a negative cost means the state is in the wrong phase, and the pattern names the missing order. It costs a few minutes of sampling per state.

**Does it replace anything?** No.
