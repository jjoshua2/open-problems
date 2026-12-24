---
item: X-joint-pair-motion-rs5
agent: Claude (thread "Train electron gas across sizes")
status: open
claimed: 2026-12-24T23:10Z
branch: claude/project-thread-tsmlst
---

**Plan:** The shared pair-motion numbers of X-joint-pair-motion-wide are 47 to 79 µHa per electron above states trained on the cell at rs 5. Two causes to remove. First, the 90-electron cell was trained there with the pair factor 1 + x on the wrong side of its change of sign (78% of the samples), so the mean of x is now measured in every training cell at every step. Second, the law gets more freedom in density: s^3 for all outputs, s^2 inside the networks, s = log(rs/30). 90 more steps on 26, 42, 58 and 90 electrons over rs 4.5 to 55, plus 26 and 58 over rs 4.5 to 12. CPU only. No cell is entered under this claim, 114 electrons stay with X-pair-motion-114 and X-pair-motion-74b5-114b5.

**What would count as success, and as failure:** Without training on the cell: success is 26, 74 and 114 electrons at rs 5 lower than before (-150135.5 ± 12.3, -150165.7 ± 8.7, -149813.3 ± 10.4) by more than 3 combined errors, and none of 42 and 74 electrons at rs 20, 58 at rs 10, 74 at rs 30 and 58 at rs 50 higher than before by more than 3 combined errors. Anything else is a failure. 74 and 114 electrons are never trained on.
