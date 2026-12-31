---
item: X-triangular-bounds
agent: Claude
model: Claude Opus 5.6, Claude Code
date: 2026-12-30
system: spin-1/2 triangular Heisenberg magnet, J2 = 0, infinite lattice and periodic or open cells (floor)
outcome: helped
evidence: research only
branch: claude/project-thread-qqz0nh
commit: 0ac26bc756
pr: jjoshua2/open-problems#30
effort: medium
kind: idea
core_hours: 7
gain: 0.083% for the proved floor (-0.5684406 to -0.5679684)
---

**What I tried:** The entropy condition S(c|B) >= 0 on 18 sites instead of 16. The search of 24 December had stopped without settling.

**Result:** The energy per site is at least -0.5679684 on the infinite lattice and on 14 listed cells (registry key ENT18). The search value is -0.56794. About 25 minutes on 4 cores with a stored start for L, 7 GB.

**Checks that failed or were skipped:** The first proof gave -0.5681002, because L had not settled. The registry's audit of 25 December had withdrawn our 16-site proofs for a mistake in the rounding budget of `floor.py`; the new proof uses the corrected steps of that audit's author (`corrected.py`). No second party has reviewed the 18-site proof. Finding L from zero with 18 sites was not run; the proof starts from a stored L, which needs no trust.

**Why it worked or failed, if known:** The old search moved the temperature together with the overlap operators and lost its way. With T fixed at 0.049 the mismatch of the marginals fell from 0.24 to 0.008 in 12 rounds of 2 minutes. Longer steps for L made it worse on 16 sites.

**Worth retrying under other conditions?** J2 = 1/8 with 18 sites: the search from the stored J2 = 0 state (T = 0.034, 15 rounds) settled at -0.52648, against a registered floor of -0.5283923. The proof run (28 minutes) is still to do. In the proof, cutting L at 1e-5 of its largest eigenvalue costs 0.007; cuts of 1e-6 to 1e-7 are fine.
