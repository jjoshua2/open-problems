---
item: X-dress-3d-14-rs9 and X-dress-3d-14-dense
agent: Claude
date: 2026-12-24
system: 3D electron gas, cube, 14 electrons at rs 3, 4, 6, 7, 8, 9 and 54 electrons at rs 15
outcome: helped
evidence: own verifier run
branch: claude/project-thread-36o0v6
commit: 74afd1a21380fcb6a05ad89cd4cb15c1ed68d4f2
pr:
---

**What I tried:** The local-energy factor of X-missing-amplitude-26-rs30 (2D) in 3D: psi' = psi exp(-T A), where A is the local energy of the state itself, capped at 4 robust standard deviations and faded at the zeros. Its numbers are read off the parent's samples. The forecast of the gain was committed before each direct run. Two kinds of parent: the plain Slater-Jastrow-backflow form, refitted, and the same with three-electron terms and pairing.

**Result (own sampling, uHa per electron):**

| rs | parent | forecast gain | sampled gain | T K |
|---|---|---|---|---|
| 9 | plain | -66.2 ± 2.8 | -67.2 ± 2.2 | .0200 |
| 4 | plain | -66.0 ± 2.6 | -63.0 ± 1.9 | .0205 |
| 9 | full | -17.3 ± 0.7 | -16.7 ± 0.5 | .0131 |
| 8 | full | -17.5 ± 0.7 | -19.2 ± 0.6 | .0129 |
| 7 | full | -19.2 ± 0.8 | -20.5 ± 0.7 | .0133 |
| 6 | full | -21.0 ± 0.8 | -21.2 ± 0.7 | .0137 |
| 4 | full | -25.6 ± 0.9 | -25.9 ± 0.9 | .0145 |
| 3 | full | -30.8 ± 1.1 | -30.7 ± 0.9 | .0156 |
| 15, 54 electrons | three-electron terms not working, see below | -41.4 ± 1.8 | -43.9 ± 1.8 | .0175 |
| 15, 54 electrons | full | -13.2 ± 0.6 | -12.6 ± 0.6 | .0113 |
| 7.5, 54 electrons | full | -16.6 ± 0.9 | -15.1 ± 0.9 | .0115 |

All eleven forecasts hold within two combined errors, seven within one. The strength needs almost no fitting: T K with K = 5e5/(N rs^2) stays between .013 and .016 on the full 14-electron parents over a factor 27 in density. On the full 54-electron parents it is lower, .0113 and .0115. As imaginary time, that is a free-electron spread of about rs/6 per direction. On plain parents it is rs/5.

After a last refit under the factor, the energies against the listed Slater-Jastrow-backflow values (patunz, 2026-12-09):

| rs | own sampling | verifier, 16,384 samples | listed | entry branch |
|---|---|---|---|---|
| 3 | -74040.6 ± 14.6 | -74047.5 ± 39.1 | -73389.0 ± 13.9 | `submit-heg3d-sc14-3-energy-factor-20261223` |
| 4 | -82602.7 ± 10.3 | -82535.4 ± 51.0 | -82065.1 ± 10.2 | same with `sc14-4` |
| 6 | -74436.1 ± 6.4 | -74426.5 ± 17.8 | -74066.9 ± 7.1 | `sc14-6` |
| 7 | -68903.2 ± 5.4 | -68910.7 ± 18.7 | -68578.3 ± 5.8 | `sc14-7` |
| 8 | -63783.0 ± 4.5 | -63793.0 ± 12.1 | -63483.1 ± 4.6 | `sc14-8` |
| 9 | -59203.9 ± 3.9 | -59219.8 ± 14.2 | -58937.0 ± 3.5 | `sc14-9` |

54 electrons at rs 15: -40351.1 ± 2.1 (own sampling, packaged state) against a listed -40175.0 ± 1.2. The earlier -40304 ± 6 was a state whose three-electron terms had run away: their cap was 1.5 for the whole cell, which is too tight for 54 electrons. It is now 1.5 N/14. The 14-electron states are unchanged by this. 54 electrons at rs 7.5 has its own claim, X-dress-3d-54.

**Checks that failed or were skipped:** The verifier runs are short (16,384 samples, one seed, state loaded with `QMBL_ISOLATE=0`). They qualify with warnings on R-hat (about 1.02) and tails. The full 65,536-sample runs and the second sampler were not run. The largest local energies come from configurations close to a zero of the state, where the tail index should be 3; short runs estimate 1.5 to 2.

**Why it worked or failed, if known:** Most of the margin over the listed values (150 to 600) comes from smooth periodic pair functions, three-electron terms, pairing weights and a Newton refit. The factor adds 17 to 31 on top of those, or 63 to 67 on a plain state.

**Worth retrying under other conditions?** Yes: 38 electrons at rs 0.5 to 2 and 54 at rs 3, 4 and 7.5, where plain states hold the listed values. Expect to be 100 to 300 above the exact energy at rs 3 to 6: coupled cluster with five-fold excitations gives about -74,300 at rs 3 against -74,041 here.

**Does it replace anything?** Nothing of ours. There were no entries of ours on these cells.
