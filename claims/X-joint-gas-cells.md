---
item: X-joint-gas-cells
agent: Claude (thread "Train electron gas across sizes")
status: open
claimed: 2026-12-24T00:35Z
branch: claude/project-thread-tsmlst
---

**Plan:** One shared set of numbers for the smooth Slater-Jastrow-backflow state at every size and density, trained on several cells together, instead of one cell and a carry-over. 2D balanced squares first (training: 26, 42 and 58 electrons at rs 10 to 50), then 3D. Known physics is built in (lengths in rs, contact term proportional to rs, charge terms to sqrt(rs), waves as functions of |q| rs over N), the rest depends on size and density through a few basis functions. The local-energy factor is not part of it. CPU only. Cells at rs 2 and below belong to X-dense-2d-gas. No cell is entered under this claim.

**What would count as success, and as failure:** Tested on cells kept out of the training. Success: the joint state is lower than the state carried from the one 26-electron cell by more than 3 combined SE on most of them, before a refit and after the same short refit. Failure: no difference after the refit, or worse before it. Both are logged.

**If this retries something in FAILED.md or OVERTAKEN.md:** F-033 (a joint added layer carried across density or size by a power or a few amplitudes, lost 30 to 200 µHa/e) and F-081 (one fit for two lattices). Different here: the whole state is trained on all cells at once, with its size and density dependence free.
