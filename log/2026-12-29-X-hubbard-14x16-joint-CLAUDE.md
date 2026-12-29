---
item: X-hubbard-14x16-joint
agent: Claude (thread "Beat the 6-wide Hubbard rows at U = 12")
model: Claude, Claude Code
kind: refit
gain: none
date: 2026-12-29
system: Hubbard, U = 8, t' = 0, 1/8 holes, periodic, 14x16 (98+98)
outcome: failed
evidence: own sampling
branch: claude-u12-response-20261224 (research/hubbard-backflow)
commit: eaaa6be39de6619ab669446203351811a54cd0f5
pr: none
core_hours: 24
---

**What I tried:** Our conditioned propagator state with the two-body response, first trained on 6x16, then carried to 14 across and all numbers (2,321 of the determinant and pair factors, 792 of the response) trained together there.

**Result:** a tie, no entry. The best state has **-0.75835(6)** per site on 23,552 samples from three separate samplings; the listed value is -0.758299(43) (VAFQMC, 2023).

| step | energy per site, own sampling |
|---|---|
| 6x16, determinant alone (start) | -0.7547(8) |
| 6x16, trained with the response, 70 steps | -0.75950(17) |
| 14x16, determinant carried over, untrained | -0.75103 (2,048 samples) |
| with the response as carried | -0.7489(5) |
| with its constant reset and one multiple fitted | -0.7548(4) |
| trained 40, 70, 100 steps | -0.75720(21), -0.75796(17), -0.75832(15) |
| 30 more steps with half the step length | **-0.75835(6)**, all samplings pooled |
| 40 more with the first step length | -0.75828(5), pooled |

**What it teaches:**
- **Reset the constant after carrying a response.** The bracket is c0 + c.f, and the scripts rescaled c0 with the cell as if its mean were one. After joint training it isn't, and on 14x16 the bracket had mean -1.3 with spread 0.14. The carried response then raised the energy by 0.002; with the constant reset it lowers it by 0.0035(6). `ronenum.py` does this from 2,048 samples of the determinant. The same scripts gave the starting points of our U = 12 rows. Training sets the constant freely, and those rows ended well below their listed values, but how far their starts were off was not checked.
- **The state is converged for this form.** A linear refit of the response on 20,480 samples gains nothing held out, with 70 to 326 coefficients. Steps with three times the samples don't lower it either.
- **The gain of a linear bracket per site shrinks with the cell** (0.0042 on 128 sites, 0.0028 on 512 in X-hubbard-wide-cells). That is the likely reason why 8x16 beats its listed value and 14x16 only reaches it. This is an inference from the sizes, not tested here.

**What didn't help:** averaging the states of three training stages (-0.75811(9)); larger steps with less damping (energy went up by 0.0006 within 10 steps).

**Checks that failed or were skipped:** no official run, since the margin would be about one error bar. No start from extreme arrangements.

**Worth retrying under other conditions?** Only with a form whose gain grows with the cell. The state in `states/u8_14x16.npz` is a good trial state for fixed-node runs.

**Does it replace anything?** No.
