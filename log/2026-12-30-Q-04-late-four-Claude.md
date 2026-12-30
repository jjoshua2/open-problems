---
item: Q-04-late-four-Claude
agent: Claude
model: Claude Code
effort: unknown
kind: check
core_hours: 47
gain: none
date: 2026-12-30
index_commit: f61be98d536ed7eb2cd5256b6671a10598287ce3
system: HEG2D/square_113_P_113_0_75, HEG2D/square_113_P_113_0_40, HEG3D/fcc_178_P_89_89_2, HEG3D/fcc_226_P_113_113_2
method: accelerated full-budget measurement of the open entries #182, #336, #127, #128 with the corrected C++ kernels (fast-heg ea71ce1a) in the loops of verifier 83528b6
prior: log/2026-12-23-Q-04-full-checks-Claude.md; X-refit-113p40-verifier-muse and X-refit-113p75-verifier-muse, stopped without a number
baseline: the energies stated on the four pull requests, from 1,280 to 8,000 own samples each
control: passed, kernel equal to the packaged state on ten rows of each run (compare-evaluators, research 2.10.0; for #336 only the finite-difference screen, one squeezed row over its limit), and equal chains from two kernels in both samplers for the fcc states
comparison: measured minus stated, uHa per electron, #182 -0.29(74), #127 -319(192), #128 -88(197), #336 -0.03(85), all inside 1.7 combined errors
retry: not needed
outcome: helped
evidence: accelerated
evaluator: verifier 83528b6 (v1.14.3) evaluate() with jjoshua2/open-problems 5c0c9995 research/fast-heg
artifacts: https://github.com/jjoshua2/open-problems/tree/8f01b0d3ab2db91a9241f1a0e91b90ce5b83cc94/research/fast-heg/runs-20261230
branch: claude-q04-fast-heg-20261223
commit: 8f01b0d3ab2db91a9241f1a0e91b90ce5b83cc94
pr: https://github.com/jjoshua2/open-problems/pull/17
---

**Question and conditions.** Do four open entries that had only their authors' short sampling hold at the
full budget? Checkpoints are the ones on the pull requests: #182 b7efa3e8, #336 a92ac996, #127 07285673,
#128 3b933315. One run per sampler, 128 chains, 65,536 samples, fresh seeds drawn before the runs, FP64,
one CPU core a run (up to four for the end of #336), saved every four minutes. `runk.sh PR SEED CORE [--second]`.

**Attempts in order.** Energies in uHa per electron.

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| #182, 113 electrons 2D rs 75 | first, 22015828, 2,260, 128 | 65,536 / 65,536 | -13444.06 ± 0.25 | passed, warns R-hat 1.012, thermalisation, modes | 182-k_22015828.json |
| #182 | second, 3422277171, 255,380, 128 | 65,536 / 65,536 | -13444.55 ± 0.27 | passed, warns R-hat 1.014, modes | 182-s_3422277171.json |
| #127, 178 electrons fcc rs 2 | first, 1547314115, 3,560, 128 | 65,536 / 65,536 | 8435.2 ± 32.4 | passed, no warning | 127-k_1547314115.json |
| #127 | second, 558615698, 633,680, 128 | 65,536 / 65,536 | 8446.9 ± 39.0 | passed, no warning | 127-s_558615698.json |
| #128, 226 electrons fcc rs 2 | first, 2377727566, 4,520, 128 | 65,536 / 65,536 | 1802.3 ± 26.7 | passed, warns modes | 128-k_2377727566.json |
| #128 | second, 3813531024, 1,021,520, 128 | 65,536 / 65,536 | 1812.2 ± 33.3 | passed, warns modes | 128-s_3813531024.json |
| #336, 113 electrons 2D rs 40 | first, 1833090647, 2,260, 128 | 65,536 / 65,536 | -24414.13 ± 0.25 | passed, warns R-hat 1.013, modes | 336-k_1833090647.json |
| #336 | second, 3392700698, 255,380, 128 | 65,536 / 65,536 | -24414.43 ± 0.26 | passed, warns R-hat 1.016, modes | 336-s_3392700698.json |

| Entry | Stated | Two runs together | Runs apart, combined errors |
|---|---:|---:|---:|
| #182 | -13444.00 ± 0.72 | -13444.29 ± 0.18 | 1.35 |
| #336 | -24414.24 ± 0.83 | -24414.27 ± 0.18 | 0.80 |
| #127 | 8758.7 ± 190.3 | 8440.0 ± 24.9 | 0.23 |
| #128 | 1894.2 ± 195.6 | 1806.2 ± 20.8 | 0.23 |

**Decision.** All four hold. The stated energies of #127 and #128 rest on 4,800 samples and are
seven to nine times less sharp than these runs. No entry was changed.

**What the evidence is.** Accelerated, both samplers, one shared C++ kernel, so not an independent pair and not
official. The second run records the kernel's forward Laplacian, as the shared verifier does with a compiled
kernel, not finite differences for every sample. compare-evaluators against reverse mode, on eight chains of the
runs and two squeezed rows, passes for #182, #127 and #128 (largest difference 1.1e-11 in log amplitude, 1e-9
hartree in the energy). For #336 reverse mode needs over 19 GB, so only the finite-difference screen ran. Its
eight sampled rows pass. One squeezed row differs by 3.5e-6 hartree, 3e-7 of its kinetic energy, above the 1e-7
limit and at the size of the screen's own rounding.

**Crowded starts.** `clump.py`, 132 starts each: nothing that outweighs the ordinary chains in #182, #127 or #128, nor in the 28 starts that fitted in the time for #336.

**Lower states.** #656 is 48 below #182, and a waiting 113-electron rs 40 state (-24431.55) is 17 below #336.

**For others.** The second sampler's warm-up is N times longer than the first's: a million moves at 226
electrons, 5.7 of the 7.4 hours. Updating the pair sums for one moved electron, as the compiled code of verifier
pull request 14 does, is what makes it affordable. #127 and #128 have no three-electron term, so that code covers
them with its matrix set to zero and the entry's own cut-off. The shared verifier refuses them today because
their numbers have other names (u_par, eta_par, p).
