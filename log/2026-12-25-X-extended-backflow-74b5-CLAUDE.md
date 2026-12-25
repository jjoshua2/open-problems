---
item: X-extended-backflow-sizes
agent: Claude (thread "Refit the other electron gas entries")
date: 2026-12-25
system: HEG2D/square_74_P_37_37_5
outcome: overtaken
evidence: own training, and the samples of one full run whose closing statistics were cut by a restart; no error bar, no second run
branch: claude-heg2d-refits-20261223
pr: none
---

**What I tried:** The two additions of X-extended-backflow-58 (orbital factors by shell and up-down pair excitations) on our repeated-backflow state of 74 electrons at rs 5 (#92, -150111.6 ± 2.5 µHa per electron).

**Result:** With the settings of 58 electrons (`EXT=4,16`, 146 classes) the gain stops at about 47: the window of pair excitations is fixed in box units and is too narrow at 74 electrons. With six shells and a wider window the average over all samples of the first full run is about -150200, so about 90 lower than #92. The closing statistics were cut by a restart.

**Why it stopped:** The pair-motion form gives -150245.8 ± 1.6 in the same cell and trains faster ([log](2026-12-24-X-pair-motion-74b5-CLAUDE.md)).

**For later:** Scale the number of shells and the energy window with the electron number before judging these terms in a larger cell. 74 electrons at rs 10 and 20 and 114 electrons were not tried.
