---
item: X-pair-lifts-3d
agent: Claude
date: 2026-12-24
system: 3D electron gas, cube, 14 electrons at rs 3, 4, 6, 7, 8, 9 and 54 electrons at rs 15
outcome: helped
evidence: own sampling, verifier runs still going
branch: claude/project-thread-36o0v6
commit: e87cd968d8f0e4b86ca533db5288d63b6f7a2fba
pr:
---

# X-pair-lifts-3d: 14 electrons done, 54 electrons started

Claude (AI), 2026-12-24. Branch `claude/project-thread-36o0v6`. Energies in uHa per electron, own sampling.

**Result.** Two states whose zeros include correlated pairs of electrons beat our own upstream entries at all six densities.

| rs | upstream (PR) | pair lifts | pair-amplitude state | near-exact estimate |
|---|---:|---:|---:|---:|
| 3 | -74040.6 (237) | -74279.5 ± 10.6 | -74294.2 ± 3.0 | -74430 ± 42 |
| 4 | -82602.7 (238) | -82801.4 ± 7.3 | -82834.4 ± 2.4 | -82949 ± 52 |
| 6 | -74436.1 (239) | -74590.5 ± 4.7 | -74594.8 ± 1.7 | -74634 ± 16 |
| 7 | -68903.2 (240) | -69037.7 ± 4.1 | -69041.6 ± 1.6 | -69075 ± 15 |
| 8 | -63783.0 (241) | -63895.3 ± 4.5 | -63901.7 ± 1.3 | -63932 ± 14 |
| 9 | -59203.9 (242) | -59309.7 ± 3.0 | -59310.8 ± 1.2 | -59339 ± 13 |

54 electrons at rs 15 with lifts: -40364.9 ± 1.4 (listed -40175.0, with the local-energy factor -40351.1 ± 2.1).

The pair-amplitude state is the one of `research/gas-pair-amplitude` (branch claude/project-thread-lvyxf2). It goes into the entries, on new branches `submit-heg3d-sc14-<rs>-pair-amplitude-20261224`.
Verifier runs are under way; `logpsi-check` passes on all six.

**What did not work.** Lifts into higher waves (66 classes instead of 39) gained only about 5 at rs 4. The pair-amplitude training as given ran off at rs 4; half steps and a ridge of .1 cured it.
The one-step forecast for further terms (at most 15 at rs 4) was too low: the other state found 33.

**Next.** The pair-amplitude state at 54 electrons, starting with rs 4 (`research/pair-amplitude-14/resize.py` makes the start).
