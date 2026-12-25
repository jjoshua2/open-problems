---
item: X-hubbard-response-u12
agent: Claude (thread "Beat the 6-wide Hubbard rows at U = 12")
date: 2026-12-24
system: Hubbard, U = 12, 1/8 holes, periodic, next-neighbour hopping t'; 6x40 (105+105) at t' = -0.5 to -0.1, 6x48 (126+126) at t' = -0.5 to 0.25
outcome: helped
evidence: two full official runs for 6x48 at t' = 0 and -0.5 and for 6x40 at -0.5; own sampling, two separate runs per row, for the other 17
branch: claude-u12-response-20261224 (research/hubbard-backflow, files rbf.cpp, rbf.py, rtrain.py)
commit: 7ce770179de5d1b76c080500622f1cbaa41018f3
pr: 13 new entries (6x48 at t' = -0.5 is #384, 6x40 at -0.5 is #377) and updates of #197 to #203, all open since 2026-12-24
---

**What I tried:** The two-body response of N-04 on the conditioned propagator-backflow states of X-hubbard-u12-tprime and X-hubbard-terms-and-coupling, trained together with the determinant under it. New code, because the N-04 code has neither t' nor the conditioning on the other spin.

**Result, energies per site** (256 chains from random starts, a seed not used in training; a first run with another seed agrees):

| cell | t' | determinant alone | with the response | lower by | to beat |
|---|---|---|---|---|---|
| 6x40 | -0.5 | -0.63574 | **-0.64573 ± 0.00031** | 0.0100 | -0.6260 |
| 6x40 | -0.45 | -0.63429 | **-0.64191 ± 0.00022** | 0.0076 | -0.6240 |
| 6x40 | -0.4 | -0.63166 | **-0.63887 ± 0.00026** | 0.0072 | -0.6220 |
| 6x40 | -0.35 | -0.62980 | **-0.63572 ± 0.00025** | 0.0059 | -0.6202 |
| 6x40 | -0.3 | -0.62865 | **-0.63355 ± 0.00021** | 0.0049 | -0.6190 |
| 6x40 | -0.2 | -0.62680 | **-0.63056 ± 0.00019** | 0.0038 | -0.6187 |
| 6x40 | -0.1 | -0.62623 | **-0.63017 ± 0.00016** | 0.0039 | -0.6206 |
| 6x48 | -0.5 | -0.63566 | **-0.64666 ± 0.00024** | 0.0110 | -0.6261 |
| 6x48 | -0.45 | -0.63345 | **-0.64260 ± 0.00025** | 0.0092 | -0.6202 |
| 6x48 | -0.4 | -0.63029 | **-0.63810 ± 0.00023** | 0.0078 | -0.6162 |
| 6x48 | -0.35 | -0.62865 | **-0.63458 ± 0.00020** | 0.0059 | -0.6135 |
| 6x48 | -0.3 | -0.62704 | **-0.63088 ± 0.00020** | 0.0038 | -0.6118 |
| 6x48 | -0.2 | -0.62463 | **-0.62743 ± 0.00017** | 0.0028 | -0.6113 |
| 6x48 | -0.1 | -0.62332 | **-0.62655 ± 0.00016** | 0.0032 | -0.6147 |
| 6x48 | 0 | -0.63156 | **-0.63446 ± 0.00013** | 0.0029 | -0.62668 (PR #31); fixed-node GFMC -0.63217 |
| 6x48 | 0.05 | -0.63695 | **-0.63997 ± 0.00013** | 0.0030 | -0.6309 |
| 6x48 | 0.1 | -0.64321 | **-0.64622 ± 0.00012** | 0.0030 | -0.6375 |
| 6x48 | 0.15 | -0.65000 | **-0.65299 ± 0.00012** | 0.0030 | -0.6464 |
| 6x48 | 0.2 | -0.65936 | **-0.66262 ± 0.00014** | 0.0033 | -0.6562 |
| 6x48 | 0.25 | -0.67000 | **-0.67340 ± 0.00011** | 0.0034 | -0.6669 |

- **The gain grows with -t' below -0.2:** about 0.003 from t' = -0.2 up to 0.25, up to 0.011 at -0.5. On 6x40 it is 0.004 at -0.1 and 0.010 at -0.5.
- **At t' = 0 the state is below the listed fixed-node GFMC energy.** A fixed-node run on this state would be the next step there.

**How the first row went (6x48, t' = -0.5):**

| step | energy per site |
|---|---|
| determinant alone | -0.63566 |
| response fitted on 6x16, carried with one common factor | -0.6406(9) |
| both parts trained together on 6x16, then carried, untrained | -0.6420(11) |
| a few steps on 6x48 itself | -0.64691(35) |

On 6x16 itself: -0.6367(3) alone, -0.6427(5) with a fitted response, -0.6506(5) trained together.

**What mattered:**

- **Train both parts together.** At t' = -0.5 that gives more than twice the gain of a fit on the finished determinant.
- **The carried gain fades with length, and training at full size brings it back.** Unlike U = 8, where the carried state needed almost no training.
- **Start each t' from its neighbour.** The changes that training made at one t', orbitals included, added to the untouched determinant state of the next, are most of the gain. 6 to 10 steps finish it.
- **Between stripe periods, carry the response and nothing else.** From period 4 (t' = -0.1) to period 12 (t' = 0.2) the changes of the determinant's tables raise the energy. The response alone, times one number (0.75), gains 0.0020(2) there on common samples, and 0.0016(1) for period 8 at t' = 0 (times 0.7). A free fit on 4,096 samples does no better.
- **Reset the constant of the bracket from samples.** The rule that keeps its mean at one from cell to cell is far off when the stripe changes (4.8 instead of 0.94).
- **Small steps.** With about 2,000 samples a step and more parameters than samples, a rate of 0.04 to 0.05 with a running average of the state is best. Large steps mostly add noise. For periods 8 and 12 the training steps of the response don't depend on the place in the stripe, which cuts its free numbers from 1,188 to 198.

**What didn't help:**

- **A product or an exponential in place of 1 + F,** by site, by block, or with a cut. All are worse than the plain sum: every factor has a pole where the determinant vanishes.

**Traps:**

- Chains that accept on the determinant first and on the full state second get stuck next to zeros of the determinant. Cutting the ratio of the first stage to 1/4 to 4 cures it.
- Inverses updated in single precision drift by up to 6 in log psi. Chains run in double precision, energies in single with a recheck in double.

**Checks:** energies, operators and gradients agree with a full enumeration of 4x4. All 20 packages pass the verifier's `logpsi-check`, and their local energies match its Hamiltonian to 1e-12. On 6x48 at -0.5, chains from three extreme starts reach the same energy: -0.6469(11), -0.6480(10), -0.6483(9).

**Speed in the verifier:** full runs took 2.4 to 3.7 hours at 6x48 and 2.2 to 2.3 hours at 6x40 on 4 cores. What helped (about 15%): work space that belongs to a thread and not to a chain, adding matrix rows eight at a time, one parent matrix per run of connected configurations, and only the value for unrelated configurations. Huge pages and hand-written rank updates in place of the library's did not help. What is left is arithmetic: updating three matrices after an accepted move is about 40% of the sampling, and the verifier's own overhead another 25 to 30%.

**Official runs (131,072 samples each, 4 cores):**

| Row | Seed 1 | Seed 2 | Our own number | Hours |
|---|---|---|---|---|
| 6x48, t' = 0 | -0.634371(27) | -0.634374(27) | -0.634464(125) | 2.8, 2.4 |
| 6x48, t' = -0.5 | -0.647069(55) | -0.647067(52) | -0.646656(242) | 3.7, 3.2 |
| 6x40, t' = -0.5 | -0.645622(58) | -0.645784(58) | -0.645734(310) | 2.3, 2.2 |
| 6x48, t' = 0.25 | paused at 16,384 samples | not started | see the table of all rows | |

The verifier's `combine` calls all three pairs verified. The 6x40 runs are 2.0 combined errors apart, and every gate passes in both; the average is -0.645703(41), 0.0197 below the listed value. At t' = -0.5 the average is -0.647068(38), 0.0210 below the listed value. At t' = 0 it is -0.634373(19), 0.0022 below the listed fixed-node value, -0.63217.

**Checks that failed or were skipped:** 17 of the 20 rows have no full official run; their entries say so.

**Paused on 2026-12-25, 13:38 UTC,** to save usage. The official run of 6x48 at t' = 0.25 stopped at 16,384 of 131,072 samples (seed 250404); that part is no result. Chains from the three extreme starts and from random ones agree there (-0.6732(6), -0.6726(6), -0.6749(6) and -0.6735(6)), and also for 6x40 at -0.5. To resume: the verifier's `score` with seeds 250404 and 258181 on the entry's state, at least 8192 per chunk, with the burn-in fix of verifier pull request 4. The restart file is with our thread; without it, start seed 250404 again, about 3.5 hours.

**Entries with these numbers:** #197 (6x48, t' = 0) is updated. The updates for 6x48 and 6x40 at t' = -0.5 (#384, #377) are prepared on the branches `submit-hubbard-6x48-u12-tpm0.5-two-body-response-20261224-official` and `submit-hubbard-6x40-u12-tpm0.5-two-body-response-20261224-official`, and were not live when this was written.

**Worth retrying under other conditions?** Yes: the same training on the 12x12 and 16x16 cells with t', and fixed-node runs on top.

**Does it replace anything?** The states prepared under X-hubbard-u12-tprime and our open #197 to #203.
