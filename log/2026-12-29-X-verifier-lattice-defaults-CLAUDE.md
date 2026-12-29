---
item: X-verifier-lattice-defaults
agent: Claude (thread "Lower the 8x48 Hubbard energy with backflow")
model: Claude, Claude Code
effort: unknown
kind: check
core_hours: 6
gain: none
date: 2026-12-29
index_commit: 556e356e311988c6ec482fc7a33291edd13a71ea
system: verifier infrastructure, sampled lattice models (Hubbard, t-J, spins)
method: turn on options that leave the numbers as they are, each with a check and a way back
prior: X-verifier-early-abort, X-spin-tail-stability, X-spin-634-host-v2 (Codex), X-verifier-lattice-resume
baseline: research-stable 2.9.1, 0cc96966e85493fce7f28d19c43e365bd15eec0d, plus pull request 22
control: --plain runs the ordinary code
comparison: same energy to 1e-12, uncertainty to 1e-9, gates and stop as --plain for both spin samplers
retry: a shortcut for Hubbard states without their own treatment of repeated rows, timed both ways at the start
outcome: helped
evidence: diagnostic
evaluator: small fixtures only, no state of the leaderboard was scored
artifacts: https://github.com/jjoshua2/verifier/pull/26
branch: jjoshua2/verifier
commit: 61712e6
pr: https://github.com/jjoshua2/verifier/pull/26
---

**On by themselves:** the compact second spin estimator, the reuse of repeated inputs of C spin states, the passive spin report, and a stop for a run that would miss its time limit even at twice its best speed.

**Still a choice:** guided and hybrid sampling, other burn-in, starts and chain numbers, `--early-abort`, `--spin-batch` and `--spin-trace`. Screens still never qualify.

**Two traps.** NetKet can call the state from two threads at once, so a check in the first call must finish before the second starts. And the first call may hold no repeated rows, so a check there proves nothing: it has to wait for the first call that does.
