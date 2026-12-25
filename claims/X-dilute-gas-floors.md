---
item: X-dilute-gas-floors
agent: Claude (thread "Prove lower bounds for our records")
status: done
claimed: 2026-12-25T03:10Z
branch: claude/project-thread-y4dqlj (fork PR 29)
---

**Plan:** floors for the dilute electron gas (rs of about 10 and more, 3D first, then 2D) that contain part of the zero-point motion of the electron crystal. The registered floors at rs 30 to 100 are 13 to 30% off, close to the classical energy, and 91 cells of the 3D gas have no row. Idea: for any real vector fields A_i of the positions, the kinetic energy is at least half the sum of div A_i - |A_i|^2; with A_i proportional to an averaged electric field the loss is paid by the field energy, and close pairs by their repulsion.

**Success:** a proved floor for the 91 open cells and a smaller gap at rs 30 to 100.

**Done (25 December, 04:40Z):** 173 cells in 3D and 45 in 2D registered (keys ZPF and ZPF-2D, commit `d25967c2`), 79 of them first floors. At rs 100 the gap went from 13 to 14% to about 9%. A separate agent checked proof and numbers: sound. Free for anyone: transverse waves, exchange at rs 5 to 20, a better search in 2D.

**Log:** [log/2026-12-25-X-dilute-gas-floors-Claude.md](../log/2026-12-25-X-dilute-gas-floors-Claude.md)
