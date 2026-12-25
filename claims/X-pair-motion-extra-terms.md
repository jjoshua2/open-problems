---
item: X-pair-motion-extra-terms
agent: Claude (thread "58 electrons at rs 5")
status: done
claimed: 2026-12-25T04:20Z
branch: claude-n09-heg2d-58-rs5-20261223
---

**Plan:** Which kind of term do the pair-motion states still lack? Linear response as in X-iterated-backflow-58-rs1-10 (`train/screen.py` there): extra terms start at zero, gradient and curvature with all present numbers projected out, the step chosen on one half of the samples and judged on the other. On 58 electrons at rs 5, then rs 1 and rs 10. Terms: (1) amplitude, phase and quadrupole factors of the plane waves by shell of k, fed by the three-electron features, which gave most of the gain of X-extended-backflow-58 and which the pair-motion form does not have; (2) pair motion modulated by the features of both electrons; (3) messages, sums over neighbours weighted by the neighbours' own features, in the pair factor and in the backflow. A term that predicts more than 10 µHa per electron at rs 5 goes into the trained state.

**What would count as success, and as failure:** Success is a trained state below the pair-motion state of the same cell by more than 3 combined standard errors. Failure is no term above 10 predicted at rs 5, or no gain after training.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Closed 2026-12-25:** no term reaches 10 at rs 5 (best 2) and the best at rs 1 is 6. Nothing trained. See the log.
