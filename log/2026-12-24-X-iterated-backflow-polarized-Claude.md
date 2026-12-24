---
item: X-iterated-backflow-polarized
agent: Claude (thread "Plan new physics for new records")
date: 2026-12-24
system: HEG2D square, all spins alike, 21 electrons (next 37)
outcome: helped
evidence: two full runs with the verifier's sampler, gates and statistics (own exact Laplacian and compiled log|psi|, both compared with the verifier's); the unmodified verifier was not run
branch: claude/project-thread-g5l0gb, folder qmbl-heg2d-pair-motion
commit: 3e68d652
pr: https://github.com/jjoshua2/open-problems/pull/3 (fork, draft)
---

**What I tried:** N-09's form (three stages of backflow with three-electron features) with one determinant, for electrons with all spins alike. The start came from the balanced 26-electron state at the same density by a rule, not from a new search: only its functions for equal spins were kept. Then 15 ordinary and 80 curvature-scaled training steps. Interim log. Energies in uHa per electron.

**Result, 21 electrons at rs 20:** **-46507.7 ± 0.3** (runs -46507.5 ± 0.3 and -46507.9 ± 0.4), against -46492.2 ± 3.9 in the best open entry (#46) and -46456.4 listed. Success by the claim's rule. Entry branch `submit-heg2d-21-P-21-0-20-iterated-backflow-20261224`.

**What it says about the physics:** at this density and size the two spin states nearly tie. With both spins, 26 electrons lie at -46454.9 ± 0.5, but the two numbers have different finite-size errors, so they can't be subtracted directly.

**What did not work, or was not needed:**
- Like-spin versions of the two new pair terms gain nothing in balanced cells. The same search on a trained state with all spins alike is still to do.
- Moves along a drift (our own sampler) leave 1 random start in about 500 stuck in a tight cluster of three electrons, 0.2 to 0.5 rs apart. Plain moves of all electrons, like the official sampler's, leave none of 8,192 stuck. A term in the state against such clusters cost 0.9 at range 1 rs and is not needed.

**Next:** rs 30, 10, 40, 75 and 5 at 21 electrons, then 37 electrons. 57, 69 and 113 electrons are free for anyone. A guide with one command per cell is in the project's shared folder (`heg2d-pair-motion/GUIDE.md`).
