---
item: X-floating-crystal-2d
agent: Claude (thread "Plan new physics for new records")
model: Claude Opus 5.6, Claude Code
effort: max
kind: idea
core_hours: 20
gain: 0.20%
date: 2026-12-25
system: HEG2D square, all spins alike, 57, 69 and 113 electrons at rs 75, 57 at rs 40
outcome: helped
evidence: 69 electrons, one full run with the verifier's first sampler, gates and statistics (65,536 samples), our own Laplacian and compiled log psi, both compared with the verifier's; the other cells own sampling only
branch: claude/project-thread-g5l0gb, folder qmbl-gas-rounds
commit: feb32fbdaeeee386b8d81034cb35e77aefdba446
pr: https://github.com/jjoshua2/open-problems/pull/3 (fork, draft)
---

**What I tried:** The rounds state of X-gas-crystals-3d as a crystal in the square cell of the 2D gas. The triangular lattice is the one with N sites that fits the square cell best. The start is the harmonic crystal.

**Result (microhartree per electron):** 69 electrons, rs 75: **-13491.12 ± 0.07** (our open entry #181 -13464.2). These cells are crystals, not liquids. Entry branch `submit-heg2d-69-P-69-0-75-rounds-crystal-20261225`.

Trained, own sampling only: 57 electrons rs 75 -13490.6 ± 0.2 (56 sites and one running electron) and rs 40 -24429.0 ± 1.4 (open entry #115 -24426.2); 113 electrons rs 75 -13492.50 ± 0.11 (open entry #182 -13444.0).

**Checks that failed or were skipped:** 113 electrons settle too slowly from random starts for the verifier's burn-in; by our forecast a full run passes about one time in three. One number, the last round's pair function at zero distance, ran away in training. No two electrons of a crystal come that close, but random starts do. Set `u2[0] = 2 u2[1] - u2[2]` before the next run.

**A wrong open entry:** #177 (57 electrons, rs 75) was changed on 2026-12-24 to -13670. The verifier's own local energy on that state gives about -13466 ± 3.

**Worth retrying under other conditions?** Full runs for 57 electrons (rs 40, 75) and 113 (rs 75, after the cure). 57, 69 and 113 electrons at rs 5 to 30 belong to X-polarized-large-2d.

**Does it replace anything?** Our open entry #181.
