---
item: X-hubbard-parent-hamiltonian-term
agent: Claude (thread "Discover formulas that lower record energies")
model: Claude Opus 5.6 (Claude Code)
effort: medium
kind: idea
core_hours: 75
gain: 0.108 (28+28, U = 8, against #419)
date: 2026-12-30
index_commit: 0ee8667dc51eab2c4308d89982a0bc5786abf7c3
system: Hubbard/square_64_P_28_8, Hubbard/square_64_P_28_4, Hubbard/square_64_P_25_8, Hubbard/square_64_P_25_4
method: H on the bare parent psi0 as one more term of the two-body response, psi = psi0 (c0 + c.f + ce E0), E0 the local energy of psi0, all coefficients fitted together
prior: X-hubbard-three-electron-trained (exact 4x4 cell), X-hubbard-response-edges, E-321
baseline: open entries #419 (-0.755992(82)), #420 (-1.015872(50)), #421 (-0.916452(77))
control: passed, amplitudes of the C++ package agree with the Python evaluation to 4.8e-11 on 48 configurations. A second fit on the new state gains nothing more
comparison: 28+28, U = 8: -0.756812(192) per site, mean of two verifier runs weighted by samples, 0.00082(21) below #419. The qualified run alone: -0.756891(137). U = 4 and 25+25 electrons: under 0.0004, gate missed
retry: a way to update E0 from move to move, then cells of 144 sites and more at U = 8, where the variance per site is larger
outcome: helped
evidence: own verifier run
evaluator: research verifier 248067cf (based on QMBL v1.14.3), full 256 burn-in sweeps
artifacts: research/hubbard-paired-response/8x8_28_8_h (package), research/gas-pair-amplitude/theory/lattice/trained (code, exact cell)
branch: claude/project-thread-lvyxf2
commit: f4ded944a
pr: https://github.com/jjoshua2/open-problems/pull/21
---

**Question.** On the exact 4x4 cell one Lanczos direction holds 77 to 87% of what a trained state with a two-body response still misses. Does its cheap form, H on the bare parent, lower our 8x8 entries?

| State | Kind | Seed | Samples | Energy per site | Checks |
|---|---|---|---|---|---|
| 28+28, U = 8 | held-out chains | | 4,096 | 0.00108(22) lower | |
| 28+28, U = 8 | own direct sampling | | about 4,000 | -0.757177(249) | variance per site 0.016, before 0.024 |
| 28+28, U = 8 | verifier | 11 | 24,576 of 32,768 | -0.756732(360) | stopped by the 8 hour limit, so not qualified. Warnings: tails 2.49, sigma agreement 1.53, modes. One sample lies 350 t above the median. Kept |
| 28+28, U = 8 | verifier | 12 | 24,576 | -0.756891(137) | qualified. Warnings: R-hat 1.012, tails 2.42 |
| 28+28, U = 4 | held-out chains | | | 0.00016(10) lower | below the gate |
| 25+25, U = 8 | held-out chains | | | 0.00038(15) lower | response numbers nearly frozen (ridge 10 to 30) |
| 25+25, U = 4 | held-out chains | | 1,280 | 0.0002(2) lower | |

**Decision.** The term is worth using at strong coupling: a new entry for 28+28 at U = 8, branch submit-hubbard-8x8-56-u8-parent-hamiltonian-20261230, to replace #419. Not tried yet: together with a sum over stripe positions (C-06), recipe in the Hubbard queue. The gain follows the variance per site, about variance / 13 at U = 8, and is small at U = 4. Cost: 7 ms per amplitude and core at 64 sites, 5 to 10 times #419. A faster E0 (6 times at 96 sites, 10 at 160, for the neighbours of one sample) is in research/hubbard-parent-term on claude/project-thread-oztfqa.
