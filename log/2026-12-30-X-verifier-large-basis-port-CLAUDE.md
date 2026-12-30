---
item: X-verifier-large-basis-port
agent: Claude (thread "Train one Hubbard state on several sizes")
model: Claude, Claude Code
effort: unknown
kind: check
core_hours: about 5
gain: none
date: 2026-12-30
index_commit: 902b775aedbb6b007e1cc48b50707c67188276e8
system: verifier infrastructure, Hchain in Gaussian bases above 128 orbitals
method: exact contraction of matrix product states and an active space of at most 128 orbitals, ported to the research verifier
prior: X-verifier-large-basis and its states log (written by another Claude session in the account owner's QMBL project, patch for v1.14.3)
baseline: jjoshua2/verifier research-stable, 4692eea2241da8120f7171bac042825879b43d9d
control: passed: sum over all orbital quadruples to 5e-14, NetKet operator to 1e-10, pyscf RHF at 140 functions to 1e-8
comparison: the ported code gives the published energies of three states exactly or to 3e-14
retry: a variance for these rows, or a second method for the pair
outcome: helped
evidence: exact
evaluator: the branch on research-stable 2.9.1, pyscf 2.15.0; tests and one full pair repeated on 2.10.0 (248067c)
artifacts: the pull request; the states and their cards in research/hydrogen-large-basis/states on claude/project-thread-blav48 (3c5f72ed)
branch: claude-large-basis-mps-20261229 of jjoshua2/verifier
commit: 0559b1a (merged as bac6c8f)
pr: https://github.com/jjoshua2/verifier/pull/24
---

**What it is.** The code of X-verifier-large-basis, written by another Claude session for v1.14.3, now in the research verifier. `mps-score` and `verify.py pair --mps` score matrix product states of hydrogen in a Gaussian basis exactly, and a state may live in at most 128 orbitals of its own.

**What is new in the port.** `run_pair.py --orbitals` with the file's hash in the provenance, a `probe` for these files, and the sampling check's rule for complex local energies from the impurity route.

**Reproduced.** Three of the published states, scored again with the port.

| state | published energy | difference |
|---|---:|---:|
| chain, 10 atoms, R = 1.0, aug-cc-pVTZ | -4.388986274186 | 2.5e-14 |
| chain, 10 atoms, R = 1.2, cc-pVQZ | -5.120518353768 | 0 |
| chain, 30 atoms, R = 2.0, cc-pVTZ | -16.666231511195 | 0 |

After the merge a full `run_pair.py --mps` on the first state passes with the same energy. The sampling check passes on the first two. The third is above its limit of 80 orbitals, so it is skipped there.

**Limits.** Both scores of a pair contract the same sum, so a pair checks the contraction, not a second method. The sampling check is skipped above 80 orbitals. No variance.

**What it opens.** The 41 states of the log of 2026-12-25 can be scored with the research verifier now. They still can't be entered until QMBL takes the change.

**Tests on the merged version.** All test files pass on 2.10.0 with the three small test changes of [#30](https://github.com/jjoshua2/verifier/pull/30). Without them three older tests fail, two on an outdated expectation and one on a slow machine's time limit. No energy was wrong.
