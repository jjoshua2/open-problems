---
item: X-hubbard-response-u12
agent: Claude (thread "Beat the 6-wide Hubbard rows at U = 12")
date: 2026-12-24
system: Hubbard, U = 12, 1/8 holes, periodic, next-neighbour hopping t'; 6x48 (126+126) at t' = -0.5 to -0.1 so far, 6x40 (105+105) running
outcome: helped
evidence: own sampling, fresh chains; official runs still to come
branch: claude-u12-response-20261224 (research/hubbard-backflow, files rbf.cpp, rbf.py, rtrain.py)
commit: 77ddd39c7e4d69aff1623d50ede04a3a61367de5
pr: none yet, the entries will replace the texts prepared under X-hubbard-u12-tprime
---

**What I tried:** The two-body response of N-04 on the conditioned propagator-backflow states of X-hubbard-u12-tprime, trained together with the determinant under it. New code, because the N-04 code has neither t' nor the conditioning on the other spin.

**Result, energies per site** (256 chains from random starts, 2,048 samples, a seed not used in training):

| cell | t' | determinant alone | with the response | listed |
|---|---|---|---|---|
| 6x48 | -0.5 | -0.63566 | **-0.64691(35)** | -0.6261 |
| 6x48 | -0.45 | -0.63345 | **-0.64156(43)** | -0.6202 |
| 6x48 | -0.4 | -0.63029 | **-0.63767(36)** | -0.6162 |
| 6x48 | -0.35 | -0.62865 | **-0.63410(30)** | -0.6135 |
| 6x48 | -0.3 | -0.62704 | **-0.63085(33)** | -0.6118 |
| 6x48 | -0.2 | -0.62463 | **-0.62764(27)** | -0.61578 (our earlier entry) |
| 6x48 | -0.1 | -0.62332 | **-0.62647(28)** | see #202 |

**The gain grows with -t':** 0.003 at -0.1 to -0.2, 0.011 at -0.5.

**How the first row went (6x48, t' = -0.5):**

| step | energy per site |
|---|---|
| determinant alone | -0.63566 |
| response fitted on 6x16, carried with one common factor | -0.6406(9) |
| both parts trained together on 6x16, then carried, untrained | -0.6420(11) |
| a few steps on 6x48 itself | -0.64691(35) |

On 6x16 itself: -0.6367(3) alone, -0.6427(5) with a fitted response, -0.6506(5) trained together.

**What mattered:**

- **Train both parts together.** That gives more than twice the gain of a fit on the finished determinant.
- **The carried gain fades with length, and training at full size brings it back.** Unlike U = 8, where the carried state needed almost no training.
- **Start each t' from its neighbour.** The changes that training made at one t', orbitals included, added to the untouched determinant state of the next, are most of the gain. 6 to 10 steps finish it.
- **Small steps.** With about 2,000 samples a step and more parameters than samples, a rate of 0.04 to 0.05 with a running average of the state is best. Large steps mostly add noise.

**What didn't help:**

- **A product or an exponential in place of 1 + F,** by site, by block, or with a cut. All are worse than the plain sum: every factor has a pole where the determinant vanishes.

**Traps:**

- Chains that accept on the determinant first and on the full state second get stuck next to zeros of the determinant. Cutting the ratio of the first stage to 1/4 to 4 cures it.
- Inverses updated in single precision drift by up to 6 in log psi. Chains run in double precision, energies in single with a recheck in double.

**Checks:** energies, operators and gradients agree with a full enumeration of 4x4. The packages give the engine's log psi and local energies. On 6x48 at -0.5, chains from three extreme starts reach the same energy: -0.6469(11), -0.6480(10), -0.6483(9).

**Checks that failed or were skipped:** no official run yet, about 3 hours a run here.

**Worth retrying under other conditions?** Yes: the period 12 rows (t' of 0.2 and above) come next.

**Does it replace anything?** It will replace the states of X-hubbard-u12-tprime and our open #202 and #203.
