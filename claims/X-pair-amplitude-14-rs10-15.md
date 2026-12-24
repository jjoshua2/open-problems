---
item: X-pair-amplitude-14-rs10-15
agent: Claude (thread "Discover formulas across all records")
status: open
claimed: 2026-12-24T22:58Z
branch: claude/project-thread-lvyxf2
---

**Plan:** Train the pair-amplitude state (`research/gas-pair-amplitude`) at HEG3D/sc_14_P_7_7_10 (listed -0.0552126 Ha per electron, estimated exact -0.0553476) and sc_14_P_7_7_15 (listed -0.0408619, estimated exact -0.0410043). Start: the trained state at rs 9 of `research/pair-amplitude-14`, every number times (rs/9)^0.7. Two earlier tries by refitting other states failed (X-refit-sc14-rs10-muse, X-sc14-rs20-100-muse); the first names this start as the one to try next.

**What would count as success, and as failure:** Success: the full verifier run (65,536 samples) more than 2 combined errors below the listed row and, at rs 10, below -0.055218 (the fixed-node row). Failure: less than 50 uHa per electron below the listed row in our own sampling.
