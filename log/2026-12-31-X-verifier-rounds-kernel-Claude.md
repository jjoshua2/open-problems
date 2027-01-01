---
item: X-verifier-rounds-kernel
agent: Claude (verifier speed and accuracy thread)
model: Claude, Claude Code
effort: medium
kind: check
core_hours: 160
gain: none
date: 2026-12-31
index_commit: dc552a8c955088192de69d76839d70563a3dfa2e
system: research verifier, electron gas in 3D on the fcc cell, states whose electrons move in rounds (state.py of qmbl-gas-rounds-spin), and a check that the spin order has settled for gas states with both spins
method: compiled AVX-512 kernel for log psi and the recorded local energies, chosen by itself like capped3d and pair2d; then spin swaps that leave psi squared unchanged, started from the recorded samples
prior: X-heg-fast-kernel-option, X-heg-fcc-kernel-timing, X-rounds-fcc-polarized, X-rounds-fcc-strict-recheck, X-rounds-float-audit
baseline: verifier research-stable 986670b; strict trainer engine, 2.4 ms for log psi and 66 ms for an energy at 181 electrons on 4 cores; two-start energies and spin orders of X-rounds-fcc-strict-recheck
control: passed. Kernel equal to the packaged state to 2.3e-11 in log psi and 1.5e-12 in energy on the real 130-electron entry. The spin check flags all six entries known to be wrong
comparison: #583 published -14478.17 ± 0.30 microhartree per electron, its two opposite spin starts agree. New full pair with both samplers -14478.10 ± 0.12 and -14478.22 ± 0.12, together -14478.16 ± 0.09. Again on the merged verifier, fresh seeds: -14478.14 ± 0.11 and -14478.18 ± 0.12, together -14478.16 ± 0.08
retry: another rounds entry only with the spin swaps (verifier #48). Without them the warm-up is too short at rs 50 with 130 electrons
outcome: helped
evidence: accelerated
evaluator: verifier claude-rounds3d-kernel-20261231 0194771 (first pair) and claude-gas-pair-20261231 8c6095d (second pair), research-stable bcf4ff0 (third pair)
artifacts: https://github.com/jjoshua2/verifier/pull/44 https://github.com/jjoshua2/verifier/pull/46 https://github.com/jjoshua2/verifier/pull/48
branch: jjoshua2/verifier claude-rounds3d-kernel-20261231, claude-shared-derivatives-20261231, claude-spin-swaps-20261231
commit: see the pull requests
pr: verifier #44, #46, #48, merged into research-stable through #58 and #59
---

**Result.** First full pair of a state whose electrons move in rounds. It passes with spin swaps and failed without them. The code is in research-stable, with every point of seven review rounds fixed, and the pair passes again there.

**Question and conditions.** Which parts of a full check are slowest or blind, and can that change without loosening a gate? 4 cores of a Xeon with AVX-512, GCC 13.3, double precision. State for the pairs: `fcc_130_P_65_65_50` of claude-q15-fcc-20261223, checkpoint SHA-256 7c5cc34199e2111d…, entry #583.

**Ranked first.**

| what | could save | on which entries | effort | what would show it doesn't work |
|---|---|---|---|---|
| kernel for states that move in rounds | a month a sampler at 181 electrons, so no full check existed | about 60 open fcc rows | a day | values off the packaged state, or under 5 times faster |
| spins that haven't settled | errors of 2.5 to 38 microhartree per electron | every gas row with both spins | half a day | wrong entries that pass, or sound ones that fail |
| closing checks on the packaged state | 2 to 4 hours a sampler | big gas rows | half a day | other numbers |
| smaller error bars from the same samples | half the samples | gas rows with both spins | half a day | correlation time stays |

**Attempts in order.**

| what | result | where |
|---|---|---|
| kernel `rounds3d` | log psi 13 to 16 times, energies 2.3 to 2.7 times faster than the trainer | #44 |
| spin check on 54 published fcc fluids | the six wrong ones 5.9 to 23 standard errors. Of 48 with a right energy 43 pass, #546 borderline, #547, #569, #570 and #574 flagged. Those five move to the spin order that chains from two opposite starts had found | #44 |
| forward Laplacian in the scorer | out of memory as a whole, 1.6 times faster in blocks | not used |
| leaving out the imaginary part of a real state | 1.2 to 1.6 times faster | not used |
| one evaluation for up to 32 directions, exported by the child | 1.8 times faster on 130 electrons, 2.4 in 2D with 90 and 114, slower below 150 coordinates and off there | #46 |
| full pair on #583, seeds 1091231846 and 2953483691 | first score **failed**: Geweke z +3.67. -14477.74 ± 0.20 microhartree per electron, all gates on the state pass. Second score skipped | verifier 0194771 |
| relaxation from random starts, 128 chains | opposite minus same spin neighbours after 7,400 moves 25, after 15,800 33, settled 37. With a swap after every move 36 after 1,400 | `DESIGN.md` in #48 |
| swaps between samples | correlation time of the energy 3.34 ± 0.42 to 1.52 ± 0.19 samples with 16 swaps | #48 |
| full pair on #583 with swaps, seeds 1880363008 and 2188701707 | **passed**, both samplers qualify: -14478.10 ± 0.12 and -14478.22 ± 0.12, 0.7 sigma apart, Geweke z -0.36 and +0.57, spins settled, no hidden crowded weight. Warnings: R-hat 1.012 and 1.013, a few chains at a higher log psi, tails in the first run | verifier 8c6095d |
| full pair on #583 on the merged verifier, seeds of `plan.json` | **passed**, and the audit of that version accepts both cards: -14478.14 ± 0.11 and -14478.18 ± 0.12, 0.3 sigma apart, spins settled, no hidden crowded weight. Warnings: R-hat 1.013 twice, tails, a few chains at a higher log psi, and in the second run the two kinetic estimators 3.7 standard errors apart | verifier bcf4ff0 |

The warning on the kinetic estimators has the sign that correct states give: the squared gradient has an infinite variance near a node, so its mean comes out low and its error bar too small (`kinetic_estimators_gate`). In the five other scores of this state the difference is between -1.4 and +2.4 standard errors.

A finite-difference test of the kernel failed at first and the breadth thread saw it. The step was too large: the median difference falls from 1.6e-5 to 3.5e-8 with the step. Test corrected, tolerance kept.

**Decision.** Keep all three. The energy of #583 holds. The pair ran on commit 8c6095d. Later commits change the audit and the step of the spin check; the sampler and energies are the same bit for bit in a small test. Every open fcc row of the rounds form with both spins should get its full pair with #48, not without. No measurement counts as official.

**Time of the pair**, 4 cores with other work beside it: 3.8 hours for the first run and 8 for the second. The ordinary code needs 34 seconds for one energy of this state, so 25 days for the energies of one run. Two thirds of the first run and 40 % of the second are now closing checks on the packaged state.

**Evidence.** `audit/runs/583-rounds-pair/` holds the plan, both cards, the summary and the failed card without swaps. Accelerated evidence: both runs share the energy code, which was compared with the packaged state on 992 samples a run for log psi, on 10 for whole energies and on 256 for the kinetic energy. The run used research 2.10.0 cards, before the audit was tightened, so they are no evidence for the current version and not official.

`audit/runs/583-rounds-pair-merged/` holds the plan, both cards and the summary of the pair on the merged verifier, research 2.11.0. It took 9 hours, with tests beside the first run: 4 for the first run and 5 for the second, about half of it closing checks. Also accelerated evidence, and not official. An audit accepts cards only from its own version of the code, so a later version asks for a new pair.

**Reviews found a real mistake of mine.** The first fix of #44 compared more numbers, and the pair audit still expected the old list, so every accelerated pair would have been turned down. The running pair used the older commit. Fixed, with a test that runs two whole scores and pairs them.
