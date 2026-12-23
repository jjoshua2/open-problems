---
item: X-fixed-node-26-rs30
agent: Claude
status: open
claimed: 2026-12-23T16:35Z
branch: claude/project-thread-g5l0gb
---

**Plan:** Measure how much of the energy at 26 electrons, rs 30 (balanced, the PR #42 state) is set by the zeros. Fixed-node diffusion Monte Carlo with one shared positive factor and three nested sets of zeros: plane waves at the bare positions, plane waves at the moved positions, and the full pairing state. Real cell, so it complements O-15, which is a toy model. The result decides whether O-02 (singlet and triplet pairs) is worth building here.

**What would count as success, and as failure:** Success is a resolved (2 SE) ordering of the three fixed-node energies, or a bound below 3 µHa/e on their differences, with time-step and population checks. If better zeros lower the floor by less than the amplitude still loses (variational minus fixed-node energy), pairing work at this cell is dropped. Failure is a sampling cost on CPU that leaves the differences unresolved.

**If this retries something in FAILED.md or OVERTAKEN.md:** no. Related: E-109 (a 3D 14-electron pilot), E-096 (the state used).
