---
item: X-verifier-lattice-resume
agent: Claude (thread "Lower the 8x48 Hubbard energy with backflow")
model: Claude, Claude Code
effort: unknown
kind: check
core_hours: 6
gain: none
date: 2026-12-29
index_commit: 847b09a56d5d4799b3f075e60269c5f3c22ca445
system: verifier infrastructure, sampled lattice models (Hubbard, t-J, spins)
method: save a score after every block and continue it with the same command
prior: our own score_resume.py for v1.14.3 (first sampler only)
baseline: research-stable 2.9.1, 0cc96966e85493fce7f28d19c43e365bd15eec0d
control: unbroken runs with and without saving are identical in every bit
comparison: stopped and continued runs equal unbroken ones in energies, random keys, diagnostics and stopping block, both samplers
retry: HEG, quantum dots, hydrogen, impurity and MPS runs have no progress file yet
outcome: helped
evidence: diagnostic
evaluator: small fixtures only, no state of the leaderboard was scored
artifacts: https://github.com/jjoshua2/verifier/pull/22
branch: jjoshua2/verifier
commit: 46569e6
pr: https://github.com/jjoshua2/verifier/pull/22
---

**What it does.** `score --out` and `pair` save after every 256 burn-in sweeps and every block, and the same command continues a killed run. `--plain` turns it off. Progress of any other measurement is refused with the difference named.

**Checks.** All 30 tests of `tests/test_resume.py` pass on 2.9.1, with JAX, host, spin and t-J states, both samplers, and one full pair killed in each score.

**Good to know.** A state that keeps numbers from call to call, as our fast C++ hosts do, can differ in the last digits after a restart. The run is valid, but not the same one. `test_cli` and one isolation test exceed their own time limits on our 4 cores, the isolation test also without the change.
