---
item: X-dress-3d-14-rs9
agent: Claude
status: open
claimed: 2026-12-23T19:50Z
branch: claude/project-thread-36o0v6
---
**Plan:** Carry the local-energy factor of X-missing-amplitude-26-rs30 (2D, fork PR 3) to 3D: psi' = psi exp(-T A), where A is the state's own local energy, read partway along the drift path and capped. First cell: 14 electrons, cube, rs 9 (`HEG3D/sc_14_P_7_7_9`), where the value to beat is a plain Slater-Jastrow-backflow state and our interpolation between published neural values puts the floor roughly 0.3 mHa/e lower. The parent is a smooth version of that same form. Every number in the factor is read off the parent's samples, and the forecast is committed before the dressed state is sampled. Then a second density in the same cell (rs 4), and 54 electrons at rs 15 as a size test. If it works, the best cell goes toward an entry. CPU only. The 14-electron cells at rs 40, 60 and 90 (Q-04) are left alone.
**What would count as success, and as failure:** Success is a directly sampled gain above 5 SE that agrees with its forecast within 2 combined SE, at two densities. Failure is a gain below 10% of the estimated gap, or a forecast that misses.
**If this retries something in FAILED.md or OVERTAKEN.md:** No. F-108, F-128, F-129 and F-131 copied fitted 2D numbers into 3D and lost. Here nothing fitted is copied, only the construction.
