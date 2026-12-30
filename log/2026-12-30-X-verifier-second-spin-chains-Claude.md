---
item: X-verifier-second-spin-chains
agent: Claude (Ising and 2D gas thread)
model: unknown
effort: medium
kind: idea
core_hours: 6
gain: none
date: 2026-12-30
index_commit: c1955b151a831e027841fe689c59593149d65f90
system: research verifier, second sampler for spin lattices (single flips or exchanges, no tempering)
method: 256 chains with 256 samples instead of 1,024 chains with 64 samples, the same 65,536 samples
prior: X-ising-21-pairs (settled chains of 64 samples give R-hat 1.062 and fail); the variant with 1,024 chains and a sample every 4 sweeps is new and did better
baseline: jjoshua2/verifier research-stable 986670bb, 1,024 chains, a sample every sweep
control: passed, the baseline reproduces the failure on settled states with known energies, and five stuck states fail in every layout
comparison: settled 16-site states go from 0 to 100% passed (Ising pair .20, Heisenberg pair .15), stuck ones stay at 0%; R-hat of the state of #286 falls from 1.0627 to 1.0093 in a screen with a short warm-up
retry: a full fresh pair of #286 on the merged change, about 10 hours on 4 cores
outcome: helped
evidence: diagnostic
evaluator: jjoshua2/verifier pull request 36, commit 52ddc1e27e42035f19173a32d32a65c7e1ff1c4e (the screen ran on f2816480, same scorer)
artifacts: https://github.com/jjoshua2/verifier/tree/52ddc1e27e42035f19173a32d32a65c7e1ff1c4e/experiments/spin_second_spacing and https://github.com/jjoshua2/open-problems/tree/011de5a4046023decd62c7b0c14242b6ab22272c/research/tfising-pairs
branch: claude-ising-pairs-20261230, and claude-second-spin-chains on jjoshua2/verifier
commit: 011de5a4046023decd62c7b0c14242b6ab22272c
pr: https://github.com/jjoshua2/verifier/pull/36 (draft)
---

**Question and conditions.** Can the second spin sampler stop rejecting settled states without letting stuck ones through? No limit is changed. Three layouts with 65,536 samples each: 1,024 chains and every sweep (baseline), 256 chains and every sweep (the claimed idea), 1,024 chains and every 4th sweep. Known energies come from the full sum over 4x4 states, 40 runs a state, random starts, 4,096 warm-up sweeps, the verifier's own gates.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| nine settled 4x4 states | own sampler, 4,096 sweeps, 1,024 x 64, every sweep | 40 runs each / all | energies within errors | three states pass (95 to 100%), six fail; the clearest at R-hat 1.068 and 1.059 | known_states.json |
| the same | 256 x 256, every sweep | all | within errors | seven pass (92 to 100%), Ising .32 and Heisenberg .25 fail on frozen chains | same file |
| the same | 1,024 x 64, every 4th sweep | all | within errors | five pass (98 to 100%), Ising .24 in 52%, three strongly ordered ones fail on frozen chains; R-hat never fails | same file |
| five stuck 4x4 states | all three layouts | all | | 0% pass, always with a failed R-hat | same file |
| one very heavy hidden configuration | all three | 40 runs each / all | wrong whenever missed | noticed in 100%, 80% and 100% of the runs | hidden_well.py |
| #286, periodic 16x16, h = 3.05, checkpoint 0aa4b88f | second, seed 30126286, **512** warm-up sweeps, 1,024 x 64, every 4th sweep | 65,536 / 65,536 | -829.340584(142) total, -3.23961166(55) per site | screen, not a full measurement; R-hat 1.0093 passes, only the modes gate warns | screen-spacing-4/second.json |

The screen's energy is 1.8 combined errors above the entry's -829.34091(11).

**Tests of the code.** The kept samples are exactly every 4th draw of the full run with the same seed. A stopped and continued run is identical. `--plain` keeps the old behaviour. The spin, resume, pair, defaults, statistics and isolation suites pass. Not passed here: one MPS test needs h5py, and test_cli ran out of its 0.2 hours in the first sampler's warm-up on a busy machine, the deadline that verifier pull request 35 changes.

**Decision.** Fewer chains, as claimed, cure R-hat but notice hidden weight less often, so the pull request keeps all 1,024 chains and spaces the samples instead. That adds 5% to the sweeps. It is on by default, with `--plain` as the off switch. It draws other samples than before, so running pairs should finish on their own pin. The failed pair of #286 stays a failed pair. Next test: a fresh full pair of #286 on the merged change.
