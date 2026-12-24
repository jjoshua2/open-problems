---
item: X-dress-3d-54
agent: Claude
date: 2026-12-24
system: 3D electron gas, cube, 54 electrons at rs 15 and 7.5 (rs 4 and 3 still running); 14 electrons at rs 4 for the test of new terms
outcome: helped
evidence: own sampling, verifier runs still going
branch: claude/project-thread-36o0v6
commit: d6de8e7471014c2af948461fac5f102682891e06
pr:
---

**What I tried:** Carried the smooth Slater-Jastrow-backflow state with three-electron terms from 14 to 54 electrons, refitted it, and multiplied it by the local-energy factor. Then asked what would lower these states further: (1) the right curvature for the parameters that move the zeros (from X-missing-amplitude-26-rs30's `newton.py`), (2) a forecast of what each of 16 kinds of new term would gain, made from samples of the finished state without training (`research/dress-3d/screen.py`).

**Result (own sampling, uHa per electron):**

| rs | own sampling, packaged state | listed | factor: forecast gain | factor: sampled gain |
|---|---|---|---|---|
| 15 | -40351.1 ± 2.1 | -40175.0 ± 1.2 | -13.2 ± 0.6 | -12.6 ± 0.6 |
| 7.5 | -65445.7 ± 4.6 | -65324.6 ± 2.4 | -16.6 ± 0.9 | -15.1 ± 0.9 |

New terms, 14 electrons at rs 4, state without the factor, forecast on chains that were not used for the fit:

- Extra ripples in the pair function or the backflow function: nothing (-3.9 ± 0.5, the same as refitting the stored parameters). They did help in 2D.
- A second round of backflow is the best single addition: -17.8 ± 0.5 along the line between two electrons.
- All 232 new functions together: -48.8 ± 2.1, of which backflow alone gives -39.3 ± 1.1 and the positive factor alone -7.2 ± 0.4.
- The variance suggests 150 to 220 is missing, so no term of this kind closes the gap.

**Checks that failed or were skipped:** The first verifier run at rs 15 ran out of memory in its final gates and left no result. They evaluate 4,096 log psi at once, 13 GB at 54 electrons. The runs now going evaluate them in batches of 64.

**Why it worked or failed, if known:** The curvature used for refits so far was 1.5 to 200 times too large for the parameters that move the zeros, as in 2D. Correcting it forecasts only 7 more in total at 14 electrons and rs 4, so those zeros are already at the best of this form.

**Worth retrying under other conditions?** The second round of backflow has only been forecast, not trained. `screen.py` works for any state with samples and parameter derivatives, and takes about a minute.

**Does it replace anything?** Nothing of ours.
