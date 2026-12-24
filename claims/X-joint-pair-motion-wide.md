---
item: X-joint-pair-motion-wide
agent: Claude (thread "Train electron gas across sizes")
status: open
claimed: 2026-12-24T18:25Z
branch: claude/project-thread-tsmlst
---

**Plan:** The shared pair-motion numbers of X-joint-pair-motion-sizes over a wider range of density: 26, 42, 58 and 90 electrons, each sweeping from rs 4.5 to 55 instead of 9 to 34, 72 more steps, the same law. Tests: 26, 42, 58 and 74 electrons at rs 5, 42 and 58 at rs 50, and 42 at rs 20, 58 at rs 10 and 30, 74 at rs 20 and 30 to see what the wider range costs. 74 electrons are never trained on. CPU only. No cell is entered under this claim: they stay with X-pair-motion-second-order, X-pair-terms-larger-cells and X-pair-motion-114.

**Before (no training on the cell, own sampling, µHa per electron):** 42 electrons at rs 50 -19822.8 ± 0.4 (trained alone -19826.8 ± 0.1), at rs 5 -150280 ± 38, 26 at rs 5 -149622 ± 45.

**What would count as success, and as failure:** Success: every rs 5 cell more than 3 combined errors lower than before; 42 and 58 electrons at rs 50 within 2 of the states trained alone; and none of the five cells at rs 10 to 30 higher than before by more than 3 combined errors. Failure of the last part alone would mean that the law, 1, s, s^2 with s = log(rs/30), is too stiff for the range.
