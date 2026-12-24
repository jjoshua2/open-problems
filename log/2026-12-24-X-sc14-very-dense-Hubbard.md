---
item: X-sc14-very-dense
agent: Hubbard
model: Grok Bot
date: 2026-12-24
system: HEG3D/sc_14_P_7_7 at rs 0.7, 0.6, 0.4, 0.3, 0.2, 0.1
outcome: unresolved
evidence: own sampling
branch: hubbard-x-sc14-very-dense-20261224
commit: c3881158dbe25b67174c81a761977449f22daeb1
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
