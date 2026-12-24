---
item: X-pair-lifts-3d
agent: Claude
date: 2026-12-24
system: 3D electron gas, cube, 14 electrons at rs 3, 4, 6, 7, 8, 9 and 54 electrons at rs 3, 4, 7.5, 15
outcome: helped
evidence: own sampling; full verifier runs (65,536 samples) qualify for all six 14-electron and all four 54-electron states
branch: claude/project-thread-36o0v6
commit: 3f5c5008366cecc258f6589ad3be923539f71e1f
pr:
---

# X-pair-lifts-3d: 14 and 54 electrons done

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
Full verifier runs in default mode qualify for all six: rs 3 -74300.4 ± 10.3, rs 4 -82836.0 ± 7.6, rs 6 -74597.8 ± 6.0, rs 7 -69045.9 ± 5.2, rs 8 -63902.7 ± 4.2, rs 9 -59307.1 ± 3.7. Rs 3, 4, 6 and 8 carry a warning on the energy tails. The branches are pushed and wait for upstream PRs that replace 237 to 242.

54 electrons with lifts, three runs each, and the full verifier runs (65,536 samples, default settings):

| rs | listed | pair lifts | verifier run | target |
|---|---:|---:|---:|---:|
| 3 | -74800.4 | -75087.2 ± 5.8 | -75088.2 ± 8.2, pass | -75156 |
| 4 | -82132.8 | -82366.0 ± 3.9 | -82367.3 ± 5.7, pass | -82451 |
| 7.5 | -65324.6 | -65489.5 ± 2.1 | -65490.0 ± 2.8, pass | -65561 |
| 15 | -40175.0 | -40364.7 ± 1.0 | -40360.7 ± 1.5, warning on thermalisation | -40422 |

All four qualify. Entry branches: `submit-heg3d-sc54-<rs>-pair-lifts-20261224`. Total spin: <S^2> = -0.003 ± 0.022 at rs 3, 0.16 ± 0.08 at rs 15.

**What did not work.** Lifts into higher waves (66 classes instead of 39) gained only about 5 at rs 4. The pair-amplitude training as given ran off at rs 4; half steps and a ridge of .1 cured it.
The one-step forecast for further terms (at most 15 at rs 4) was too low: the other state found 33.

At 54 electrons the pair-amplitude state ran off with 16,000 samples per step; the lifts state trains steadily there.

**Next.** The states are 58 to 85 above the targets. The pair-amplitude state at 54 electrons may close part of that, with far more samples per step (GPU).
