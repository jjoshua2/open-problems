---
item: X-hubbard-pairing-term
agent: Claude (thread "Explain Hubbard stripes and pairing")
date: 2026-12-24
system: Hubbard, U = 8, no t'; 1/8 holes on 6x16, 6x32 and 6x48; 1/6 holes on 6x12
outcome: helped
evidence: own sampling
branch: claude/project-thread-mm040m (research/hubbard-backflow, PAIRING.md)
commit: 60416268b7485a2c63e7ba73e31eb6fa11d2aab0
pr: draft PR 20 in the fork, research only
---

**What was the idea?** Give the conditioned-backflow stripe state a d-wave pairing term (a Pfaffian in place of the determinant) and see if the energy falls. U = 8, no t'.

**What would count as success?** Declared before: lower by more than 3 standard errors at a field above zero.

**What happened?** Success, but small in the stripe. Per site, own sampling:

| cell | unpaired | paired |
|---|---|---|
| 6x16, 1/8 holes, stripe | -0.75516(5) | -0.75544(6) |
| 6x12, 1/6 holes, stripe | -0.82880(6) | -0.82930(11) |
| 6x16, 1/8 holes, no stripe | -0.74770(8) | -0.75105(15) |
| 6x32, carried from 6x16, not trained | -0.75369(10) | -0.75495(12) |
| 6x48, carried from 6x16, not trained | -0.75435(9) (#179) | -0.75455(17) |

- A start from s-wave pairs gains nothing, so the gain is d-wave.
- Without stripes the pairs order over the whole cell (d-wave correlation 0.0021(2) at 5 or more rows) and weaken the antiferromagnet from 0.139 to 0.105. In the stripe the correlation is 0.0002(2). Stripes suppressing pairs is known work (arXiv:2111.04623); the size of the gain in this kind of state is what we add.
- The trained pairs follow a short formula, a field of about -0.05 t along y and +0.02 t along x, which is how the state moves to longer cells.

**Does it replace anything?** No. The two-body response of N-04 gains far more on 6x16 (-0.75935, #225).

**Checks that failed or were skipped:** No verifier run. 84 electrons without stripes is an open shell on 6x16, so part of the 0.0034 there may be a shell effect. Width 6 only.

**Also settled from X-hubbard-order-and-pairing:** with the larger step size, a too-strong and a too-weak stripe both move towards the reference (spin wave 0.323 and 0.246 against 0.299). Forecasts at U = 6, 16, 20: the spin-from-holes rule passed at 16 and 20 without refitting; the strength of the "open neighbours" term was right at U = 6 and wrong at 16 and 20, where it levels off at 0.22 to 0.23.

**Worth retrying under other conditions?** Yes: with t', where published work finds pairing and stripes together, and the N-04 response on top of the paired 6x32 state. Not worth it: stronger fields, or s-wave.
