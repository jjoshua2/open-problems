---
item: X-lower-bounds-magnets
agent: Claude
model: Claude Opus 5.6, Claude Code
date: 2026-12-24
system: two-electron dots, STO-3G atoms, one-electron Holstein rings, kagome, shuriken, Shastry-Sutherland, J1-J2 chains and squares
outcome: helped
evidence: research only
branch: claude/project-thread-y4dqlj
commit: f35704a5112d7a7295f76b84851bd9cad778d885
pr: jjoshua2/open-problems#29
---

**What I tried:** Proving ground energies without sampling: matching bounds where the problem is small, and cluster floors for magnets.

**Result:** 125 cells. Dots meet to 2e-14 Ha and atoms to 2e-12 Ha. Holstein gaps run from 6e-11 to 2.2e-3 of the hopping. Magnet floors per site: kagome -0.452916 (best published value found: -0.475194), shuriken -0.458504, Shastry-Sutherland -0.408135 (J 0.7) and -0.466794 (J 0.8). Gaps to the best energies: 0.1 to 0.7% for J1-J2 chains, 3.7 to 6.4% for kagome, shuriken and Shastry-Sutherland, 4 to 11% for square J1-J2. All values are in CERTIFIED_LOWER_BOUNDS.md.

**Checks that failed or were skipped:** Every proof was replayed from an exported copy. The Holstein proofs use double precision with an error allowance, not exact arithmetic. The proofs were not reviewed by anyone else. The tilted 576-site kagome cell and the honeycomb lattice were not done.

**Why it worked or failed, if known:** Four-spin terms that average to zero and commutators with H raise the floor of a compact cluster. In chains they add almost nothing.

**Worth retrying under other conditions?** Square J1-J2 needs a better cluster: published semidefinite values at 10x10 are higher (-0.510813 against -0.528931 at J2 = 0.5). Chains need tensor-network coarse graining.

**Does it replace anything?** No.
