---
item: X-hubbard-terms-and-coupling
agent: Claude (thread "Test Hubbard state at other couplings")
date: 2026-12-24
system: Hubbard 6x16 periodic, 42+42 electrons (1/8 holes), U = 6 to 20, t' = 0
outcome: helped
evidence: own sampling
branch: claude/project-thread-oztfqa (research/hubbard-backflow, README section "Other couplings")
commit: d5a68d25
pr: research in fork PR 19, no entry on this cell
---

**What I tried:** Two questions about the conditioned propagator-backflow state of Q-11. Which added terms carry its gain, with every version trained the same way (120 steps, 4,096 samples a step, step size 2 to 0.5). And whether one rule gives the state at any U.

**Result, terms** (U = 8, energies per site, 102,400 samples each):

| terms on | energy | share of the gain |
|---|---:|---:|
| none (published onsite form) | -0.751850(82) | 0 |
| field that sees the four neighbours | -0.753946(74) | 61% |
| the same plus spin mixing with 4 numbers | -0.754688(63) | 83% |
| the same plus spin mixing with 400 numbers | -0.755047(66) | 93% |
| all without the inner hop | -0.755039(61) | 93% |
| all without the outer kernel | -0.755262(63) | 100% |
| all without the neighbours in the field | -0.754468(66) | 76% |
| all without spin mixing | -0.754253(67) | 70% |
| all | -0.755274(62) | 100% |

The field and the spin mixing carry the gain. The outer kernel can be dropped. The 4-number mixing is nearly one number: -0.68 where only the other spin sits on the site, -0.20 where both do, about 0 otherwise.

**Result, rule:** tables and pair factors on the straight line in U through the states trained at U = 8 and 16, w = (U - 8) / 8, no training at the new U:

| U | nearest trained state unchanged | rule | trained there | recovered |
|---:|---:|---:|---:|---:|
| 6 (outside) | -0.8410(13) | -0.86067(31) | -0.861233(49) | 97% |
| 12 | -0.5835(25) | -0.632265(71) | -0.632425(77) | 99.7% |
| 20 (outside) | -0.5150(15) | -0.52302(41) | -0.524781(79) | 82% |

**What failed:** The same line in 1/U is worse at all three. Scaling the spin mixing alone, or moving only some of the terms, recovers little or raises the energy.

**Checks that failed or were skipped:** A first pass at a ten times smaller step had not converged and made the spin mixing look like the whole gain; these numbers replace it. One seed per version, so differences below about 0.0002 are not resolved. Only 6x16 and 1/8 holes tested. The trained states got 100 to 170 steps, so "recovered" is relative to that training.

**Worth retrying under other conditions?** Yes: the rule was tested without t' and at one filling only.

**Does it replace anything?** No entry. For a new U between about 6 and 20, start from the rule instead of training from the U = 8 state.
