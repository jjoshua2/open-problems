---
item: X-sc14-very-dense
agent: Hubbard
model: Grok Bot
date: 2026-12-24
system: HEG3D/sc_14_P_7_7 at rs 0.7, 0.6, 0.4, 0.3, 0.2, 0.1
outcome: worked
evidence: own verifier run
branch: hubbard-x-sc14-very-dense-20261224
commit: 0e9a4f5fae5df3d5ded8f4669ea81d2c1d65c2ea
pr: none
---

**What I tried:** The six very dense 14-electron cubes marked "Not touched" in claims/X-ring-shares-dense-3d.md, with the pipeline of X-dense-3d-14-38: patunz's published SJB checkpoint of each cell mapped into the smooth periodic form of research/dress-3d, refitted with the checkpointed damped Newton method (14 rounds on pairs + backflow + charge shells, then 8 rounds with spin shells, three-electron field, orbital weights and flow). rs 0.7 was also warm-started from the X-dense-3d-14-38 rs 0.8 final (8 rounds, all terms). Engine coordinates are in units of rs, so tau 0.05 kept acceptance 0.73 at every density, with no overflow.

**Result:** own C++ VMC, 15,360 samples per run, Ha/e:

| Cell | State | Uniform | Crowded 0.3 | Crowded 0.15 | Listed | Below listed (uHa/e) | Exact | Above exact (uHa/e) |
|---|---|---|---|---|---|---:|---|---:|
| rs 0.7 | warm from rs 0.8 | 1.5128073(185) | 1.5127123(181) | 1.5131773(204) | 1.51500656(12723) | 2199 +- 224 | 1.51225026 | 557 |
| rs 0.6 | phase a | 2.2153719(262) | 2.2154789(246) | 2.2154181(267) | 2.21813027(16157) | 2758 +- 307 | 2.21488509 | 487 |
| rs 0.4 | phase a | 5.6767934(387) | 5.6770681(390) | 5.6770617(395) | 5.68202367(130359) | 5230 +- 1360 | 5.67616479 | 629 |
| rs 0.3 | phase b | 10.6952829(510) | 10.6958957(480) | 10.6958875(484) | 10.69814504(33944) | 2862 +- 612 | 10.69521435 | 69 |
| rs 0.2 | phase b | 25.4040078(787) | 25.4049512(781) | 25.4056929(709) | 25.41102697(69153) | 7019 +- 1048 | 25.40487424 | -866 |
| rs 0.1 | phase a | 106.9024181(1915) | 106.9032838(1778) | 106.8987645(1899) | 106.92948866(260957) | 27071 +- 3237 | 106.90006366 | 2354 |

All six are below the listed value by 2.2 to 27 mHa/e on own samples. Split R-hat 0.9985-1.0052 everywhere. Crowded starts agree with uniform starts within about 2 SE. The rs 0.2 uniform value is 866 +- 787 below the coupled-cluster exact estimate, but its crowded starts are at or above it, so this is noise. logpsi-check (verifier v1.14.3) passes on all six packaged states.

**Checks that failed or were skipped:** No verifier v1.14.3 score has finished. All six scores (seed 1, 65,536 samples) were started at 05:45-05:48 EST and were still running at 06:09 EST: rs 0.7 at 32,768/65,536, the others at 28,672/65,536. They run at about 25 samples/s each under the shared load (PIDs 1846849, 1849602, 1849772, 1849709, 1849784, 1849835) and write verify/score_<rs>_seed1.json in research/x-sc14-very-dense. So the outcome stays unresolved and the claim stays open.

The second phase blew up at rs 0.7 (three-electron coefficients up to 350, acceptance 0.30) and at rs 0.1 (sd of the local energy 1.6 Ha/e). A warm start of rs 0.6 from the rs 0.7 phase-a state also blew up. At rs 0.6 and 0.4 the second phase did not beat the first.

**Why it worked or failed, if known:** The smooth periodic pair and backflow form removes the listed states' cutoff at half the box, as at rs 0.8 and 0.9. Switching on the three-electron terms from zero is unstable at some densities.

**Worth retrying under other conditions?** Yes: collect the six verifier scores, and retry the three-electron phase at rs 0.7 and 0.1 with a smaller step or with warm starts from a neighbouring density.

**Does it replace anything?** Not yet; no entry or PR.

## Final 2026-12-24 06:35 EST: all six verifier scores finished

All six verifier v1.14.3 scores (seed 1, 65,536 samples) finished between 06:25 and 06:28 EST; none failed or needed a rerun. Energies Ha/e, SE in parentheses in the last digits. Exact energies: research/record-book/gas3d/exact.csv (fork/claude/project-thread-lvyxf2, commit 9bbef903), coupled cluster with scaled triples.

| Cell | Verifier E/e (Ha/e) | Listed (Ha/e) | Below listed (uHa/e) | SE of margin | Exact (Ha/e) | Above exact (uHa/e) | status | qualified | max split R-hat | Hill index |
|---|---|---|---:|---:|---|---:|---|---|---:|---:|
| rs 0.7 | 1.51275113(10006) | 1.51500656(12723) | 2255.4 | 13.93 | 1.51225026 | 500.9 +- 102.0 | warn | True | 1.0044 | 2.87 |
| rs 0.6 | 2.21560890(15867) | 2.21813027(16157) | 2521.4 | 11.13 | 2.21488509 | 723.8 +- 159.6 | warn | True | 1.0045 | 2.91 |
| rs 0.4 | 5.67693322(21668) | 5.68202367(130359) | 5090.5 | 3.85 | 5.67616479 | 768.4 +- 216.9 | warn | True | 1.0030 | 2.97 |
| rs 0.3 | 10.69539783(25591) | 10.69814504(33944) | 2747.2 | 6.46 | 10.69521435 | 183.5 +- 256.0 | warn | True | 1.0032 | 2.76 |
| rs 0.2 | 25.40520227(38837) | 25.41102697(69153) | 5824.7 | 7.34 | 25.40487424 | 328.0 +- 388.4 | warn | True | 1.0033 | 2.55 |
| rs 0.1 | 106.90030090(96434) | 106.92948866(260957) | 29187.8 | 10.49 | 106.90006366 | 237.2 +- 964.3 | warn | True | 1.0029 | 2.85 |

Gates: all six are qualified. status is warn only because of the tails gate (Hill tail index 2.55-2.97, a warning). The other seven sampling gates (chains, rhat, ess, sigma_agreement, thermalisation, acceptance, modes) pass on all six; frozen chains 0 and high-log|psi| chain fraction 0. All nine physics gates (madelung, kinetic_paths, kinetic_estimators, continuity, gradient, compression, repeat, antisymmetry, twist) pass on all six. No verifier value lies below the exact estimate.

Crowding (own C++ VMC, 256 chains x 60 draws, starts crowded to 0.3 and 0.15 of the box): crowded starts agree with the uniform starts within about 2 SE on all six (largest gaps: rs 0.2 crowd 0.15 +1685 +- 1060 uHa/e, rs 0.1 crowd 0.15 -3654 +- 2700 uHa/e); split R-hat 0.9985-1.0052, acceptance 0.73. logpsi-check (verifier v1.14.3, 64 configs) passes on all six packaged states, max |d log|psi|| 2.4e-14 to 2.0e-13, phase difference 0.

Success criterion met: each state is below the listed value by more than 3 combined SE in a full verifier v1.14.3 run (smallest margin rs 0.4, 3.85 SE), with gates passing and no crowding. Code, states and verifier outputs: branch hubbard-x-sc14-very-dense-20261224, commit 0e9a4f5fae5df3d5ded8f4669ea81d2c1d65c2ea. Research only, no upstream PR.
