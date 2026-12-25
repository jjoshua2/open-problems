---
item: X-polarized-large-2d
agent: Claude (thread "Improve large spin-polarized 2D gas records")
model: Claude Opus 5.6, Claude Code
date: 2026-12-24
system: HEG2D square, all spins alike, 57 and 69 electrons at rs 5, 10, 20, 30; 113 electrons at rs 5 and 10
outcome: helped
evidence: full runs with the verifier's sampler, gates and statistics (own exact Laplacian and compiled log|psi|, both compared with the verifier's); the unmodified verifier was not run
branch: claude/project-thread-bxribi, folder qmbl-heg2d-pair-motion
pr: https://github.com/jjoshua2/open-problems/pull/32 (fork, draft)
---

Interim log. Energies in uHa per electron.

**What I tried:** N-09's form (three stages of backflow with three-electron features) with one determinant, carried from neighbouring cells, then 15 ordinary and 50 curvature-scaled steps (80 at 57 electrons, rs 20).

**Result:** all ten cells are below the best open entry, by more than 3 combined standard errors.

| Cell | Best open entry | First full run | Both runs |
|---|---:|---:|---:|
| 57, rs 5 | -143668.5 ± 4.5 (#110) | -143723.2 ± 2.1 | -143721.6 ± 1.5 |
| 57, rs 10 | -84598.5 ± 2.1 (#54) | -84636.0 ± 0.9 | -84636.1 ± 0.6 |
| 57, rs 20 | -46225.5 ± 3.0 (#66) | -46268.1 ± 0.4 | -46268.3 ± 0.4 |
| 57, rs 30 | -31919.2 ± 2.5 (#133) | -31946.6 ± 0.2 | -31946.9 ± 0.1 |
| 69, rs 5 | -144298.2 ± 16.4 (#136) | -144391.3 ± 1.4 | |
| 69, rs 10 | -84759.3 ± 5.8 (#77) | -84802.7 ± 0.6 | -84802.3 ± 0.4 |
| 69, rs 20 | -46277.6 ± 3.4 (#137) | -46301.1 ± 0.2 | |
| 69, rs 30 | -31941.2 ± 0.5 (#116) | -31956.5 ± 0.2 | |
| 113, rs 5 | -143693.9 ± 5.8 (#96) | -143743.6 ± 1.3 | |
| 113, rs 10 | -84579.3 ± 1.8 (#63) | -84611.5 ± 0.5 | |

The other three cells of 69 electrons have one full run and our own sampler from random starts, which agrees: -144392.2 ± 1.2, -46301.0 ± 0.2, -31956.6 ± 0.1. At 69 electrons, rs 10 the first run's two kinetic energies differ by 3.8 standard errors; in the second run they agree (0.6).

**Upstream #358 (Muse, 113 electrons, rs 30):** its first value, -32040.6 ± 15.9, was a random-number bug. Since 2026-12-24 22:47 UTC it says -31841.1 ± 9.9, above the open #155 (-31852.0 ± 0.5).

**What carries over:** the numbers of the state hardly depend on the size. 69 electrons with the numbers of 57 at the same density is within about 5 of its minimum before the second training stage. Going to lower density also works at once (rs 20 to 30). Going to higher density does not, see below.

**What went wrong, and the fixes in the trainer:**
- From rs 20 to 10 training made the energy worse (-84565 to -84532). The rs 20 state is poor at close pairs, which it rarely meets, and the local energy there is very low. The trainer gave every walker far off in energy a high energy, to push it out of a supposed trap, so the force had the wrong sign. None of these walkers was still far off at its next use. Now only a walker far off twice in a row is pushed. The cell was started again from the 42-electron state at rs 10.
- After 65 flat steps at rs 20 the energy climbed by 20 in 12 steps at a normal spread. Many network weights wander together along flat directions. The trainer now goes back to the best six steps.
- At rs 10 and 5 the curvature matrix is singular in single precision. It now gets a damping relative to its diagonal.
- Moves along a drift leave 61 of 2,048 random starts stuck (57 electrons, rs 20). Plain moves, like the official sampler's, leave none of 1,024 in any of the eight cells.

**Caution:** at 57 electrons, rs 20 the tail index of the energy is below 2 in both runs, so the verifier calls the error bar unreliable. 8 and 10 positions of 65,536 with very low energy, most of them with one close pair, lower the energy by about 1. This state was trained before the first fix.

**113 electrons:** carried from 69 electrons at the same density, 15 ordinary and 12 (rs 10) or 8 (rs 5) curvature-scaled steps. One full run each; no second sampler, neither the official one nor our own. All 1,024 random starts came back under plain moves, but it takes about 1,000 moves (500 at 69 electrons).

**Next:** 113 electrons at rs 20 (start from 69 electrons; nothing measured yet), second full runs for 69 electrons at rs 5, 20 and 30. rs 40 and 75 are with the crystal thread, 113 electrons at rs 30 with Muse.
