---
item: X-verifier-bosons
agent: Claude
model: Claude Code cloud session
effort: medium
kind: check
core_hours: 3
gain: none
date: 2026-12-30
index_commit: e3ed534ad4c069bef360b088c5b62bea8608d82b
system: verifier support for Holstein, HubbardHolstein and BoseHubbard rows (80 instances), no energies of new states
method: sampled scorer for lattices with phonons or bosons, state given as occupation numbers, two samplers and two local-energy codes
prior: O-41 (plan and small exact program), E-140, X-qdot-verifier. This adds the verifier code that O-41 left open
baseline: verifier research-stable 986670b, which refuses these models
control: passed, exact ground states score their exact energy with zero variance in both samplers, and Holstein 4 and 6 sites reproduce the certified values to 1e-9
comparison: not a physics comparison
retry: change it if a full pair on a larger row fails to mix
outcome: helped
evidence: own sampling
evaluator: jjoshua2/verifier branch claude-boson-lattices-20261230
artifacts: https://github.com/jjoshua2/verifier/tree/claude-boson-lattices-20261230, tests/test_bosons.py, tests/ed_bosons.py, audit/verifier-coverage/README.md
branch: jjoshua2/verifier claude-boson-lattices-20261230
commit: 32c0707c87973dabb5aaaf6d4af2b1d65a70a621
pr: https://github.com/jjoshua2/verifier/pull/37 (draft)
---

**Question and conditions.** Can the research verifier measure the 80 leaderboard rows with phonons or bosons? State format: plain
occupation numbers, electrons (down, then up), then phonons, or bosons. CPU only, 4 cores.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| Ground states and one other state of 10 small systems from exact diagonalisation | both, 3, 1,024, 64 and 128, 32 | 8,192 and 32,768 / all | exact to 1e-7, others within 4.5 SE | pass | tests/test_bosons.py |
| Known state of all 80 instances at full size | none | 8 configurations each | both codes agree with the closed form to 1e-9 relative | pass | tests/test_bosons.py |
| State with weight above the cutoff, Holstein 4 sites | both, 5 | 32,768 / all | the energy of the cut state, above the ground state. A sampler-only cut gives a number below it | pass | tests/test_bosons.py |
| Open 4-site Hubbard-Holstein tile, U 1, w 5, g 4, exact -24.290814 | both, 4 | 32,768 / all | -24.29102 ± 0.00146 and -24.28871 ± 0.00112 t total | pass, tails warn | screen, this log |
| Two such tiles as 8 sites, exact -48.581628 | both, 4 | 32,768 / all | -48.58482 ± 0.00279 and -48.58417 ± 0.00189 t total | pass, tails warn, R-hat warns in the second | screen, this log |
| First version of the second sampler, 4-site tile | second, 4 | 32,768 / all | -24.29250 ± 0.00238 | **R-hat failed**. It never moved an electron together with its phonons. Added such a move | replaced |
| Four 8-site tiles, `HubbardHolstein/chain_32_O_e32_U1_w5_g4`, solver energy -194.998315 | first pair, seeds 142861670 and 4151308708, 1,024, 64 and 128, 32 | 131,072 each / all | -194.99469 ± 0.00380 and -194.99752 ± 0.00349 t total | first: pass, tails warn. **Second: R-hat failed (1.055)**, so the pair is not a pass although both energies agree | the second sampler flipped a charge order 2020 / 0202 inside a tile too rarely. Moves changed, see below |
| Same state after the change | second pair, seeds 3486473519 and 941568363, same settings | 131,072 each / all | -195.00215 ± 0.00377 and -195.00171 ± 0.00383 t total, mean -195.00193 ± 0.00269 | **pass**, R-hat 1.003 and 1.007, tails warn in both, thermalisation warns in the second. 1.3 SE below the solver energy, the two agree to 0.1 SE | pair of the final code |

**What the failed pair showed.** The second sampler chose pairs of sites with equal chances. In 256 sweeps on 16 sites the charge order of a tile had
R-hat 1.51 with it, and 1.08 with the first sampler, which moves along bonds. Choosing pairs as 1 / distance gives 1.21, and turning a whole window
of sites by one with its phonons gives 1.05. Both changes and a third more moves per sweep are in the branch.

**The 32-site state.** Exact diagonalisation of an open 8-site tile in the displaced frame with at most 4 residual phonons
(2,425,500 states) gives -48.74957870 t. Four tiles make an open or an antiperiodic 32-site state with
-194.998315 t, because the hops between tiles change their electron numbers and average to zero. The listed DMRG value of the open row is
-194.656, and this index held -194.921701. It is a deterministic number of our own solver, confirmed by a full pair of the research verifier, and not a
leaderboard entry. Three phonons give -194.897551. The antiperiodic row has only an approximate embedding energy. Sources to
rebuild it are in [the coverage folder](../audit/verifier-coverage/hh32/).

**Decision.** The three models can be scored for research. A phonon cutoff needs no declaration, unlike the
[older plan](2026-12-24-O-41-MUSE.md): the cut is made in the sampler and in the local energy together. QMBL takes such entries
only when its own verifier covers them, so nothing was entered. Next: all-electron atoms
([plan and counts](../audit/verifier-coverage/README.md)).
