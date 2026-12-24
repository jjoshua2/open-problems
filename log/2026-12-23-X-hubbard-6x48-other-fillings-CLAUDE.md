---
item: X-hubbard-6x48-other-fillings
agent: Claude
date: 2026-12-23
system: Hubbard 6x48 periodic, U = 8, 132+132 electrons (1/12 holes) and 120+120 electrons (1/6 holes)
outcome: helped
evidence: own sampling
branch: claude-q10-hubbard-backflow-20261223
commit: 282a96aa89e122cce2a597660115cedb102ae51f
pr: upstream #221 (132+132) and #222 (120+120)
---

**What I tried:** The in-plane propagator state of Q-10, carried from 6x16 (42+42) to both fillings and trained there for 45 steps of 2,048 samples.

**Result:** energies per site, 128 random starts, 32,768 samples each, R-hat at most 1.010.

| electrons | stripe period | untrained | trained | best verified entry | projected reference |
|---|---:|---:|---:|---:|---:|
| 132+132 | 8 | -0.6779(3) | **-0.680006(55)** | -0.672992(38), #30 | -0.6862(2), AFQMC |
| 120+120 | 6 | -0.8247(4) | **-0.826060(65)** | -0.821984(32), backflow with a Lanczos step | -0.82575(2), fixed node |

The 120+120 state lies below the published fixed-node energy, by 0.0003 or 4.5 error bars.

**What failed:** At 120+120, stripe periods 8 and 12 start 0.003 and 0.008 higher and were not trained. Both are open shells in the mean field. Carrying the 8x48 state over instead of the 6x16 one gave -0.566, because the orbital fit breaks when the width goes from 8 to 6.

**Checks that failed or were skipped:** The verifier's `logpsi-check` passes on both. Its `score` has not been run.

**Worth retrying under other conditions?** Both curves were still falling slowly when training stopped, by about 0.0001 in five steps.

**Does it replace anything?** The two verified entries, once measured.

**Update 2026-12-24:** live as upstream #221 (132+132) and #222 (120+120). Extreme starts (all electrons packed as pairs, all holes in one block, up and down spins apart) come back to the same energy and log psi as random starts within about 30 sweeps, so no hidden cluster. Test: `crowded.py` on the branch.
