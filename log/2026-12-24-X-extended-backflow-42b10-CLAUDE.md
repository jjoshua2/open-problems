---
item: X-extended-backflow-sizes
agent: Claude
date: 2026-12-24
system: HEG2D/square_42_P_21_21_10
outcome: helped
evidence: own verifier run (its samplers, gates and statistics at full budget; local energy from our faster formula, equal to 1e-14 Ha)
branch: claude-heg2d-refits-20261223
commit: f32f150f7a800e28266a1ac691cadbba9414f8c3
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/93 (live with M's yes, head 906aadeb)
---

**What I tried:** Orbital factors by shell and up-down pair excitations (X-extended-backflow-58) on the repeated-backflow state of 42 electrons at rs 10, 36 averaged Gauss-Newton steps with `--dt 12`.

**Result:** -85763.6 ± 1.1 µHa per electron over two full runs (-85762.6 ± 1.5 and -85764.7 ± 1.6), against -85726.7 ± 1.3 for the live state: 36.9 ± 1.7 lower. At 58 electrons the same step gave 32.

**A warning worth knowing:** the tail index of the local energy is 1.9 and 1.8, below 2, which the verifier flags as an unreliable error bar. A third run (-85763.9 ± 1.7) agrees. Pooled over 196,608 samples the index is 1.8 for the 640 largest deviations but 3.0 for the 40 largest, so the power law steepens where it matters and the variance looks finite. The large deviations are single samples in different chains and one-sided: 41 lie more than 40 robust standard deviations below the median, 1 above. The repeated-backflow state without the additions has 7 and 3 in two runs. The bulk became a quarter narrower while these samples stayed, which is why the index dropped. Not checked, but the likely place is where the wave function nearly vanishes without changing sign. A trainer that weights them more (less clipping) may gain a little.

**Checks:** both runs qualify and agree. All 2,048 uniform starts reach ordinary configurations, all 252 tight clusters dissolve, the unchanged program loads the state.
