---
item: X-verifier-cross-check-batch
agent: Claude (thread "Train one Hubbard state on several sizes")
model: Claude, Claude Code
effort: unknown
kind: check
core_hours: about 2
gain: none
date: 2026-12-30
index_commit: 902b775aedbb6b007e1cc48b50707c67188276e8
system: verifier infrastructure, the independent local-energy check of sampled lattice and Gaussian-basis hydrogen states
method: skip padded rows of the operator and choose the batch from the memory available
prior: 4f19618 of research-stable does this for the second estimator on spins only (opt-in); our draft for v1.14.3 of Dec 24, never opened
baseline: jjoshua2/verifier research-stable, 4692eea2241da8120f7171bac042825879b43d9d
control: passed: old and new evaluation agree on every row compared; every fallback is tested
comparison: same energies (largest difference 0), 17 times less time on 70 hydrogen atoms (projected against measured), 3.9 times on 16 atoms and 1.1 times on Hubbard 8x48 (measured)
retry: time it on a GPU, where larger batches should gain more
outcome: helped
evidence: diagnostic
evaluator: research-stable 2.10.0 (248067c), NetKet 3.23.0, JAX 0.8.3 on one busy CPU core
artifacts: the pull request, tests/test_rowbatch.py there
branch: claude-cross-check-batch-20261229 of jjoshua2/verifier
commit: 12c6eff (merged as fc12145)
pr: https://github.com/jjoshua2/verifier/pull/23
---

**Question.** The verifier recomputes some local energies in every block with code of its own. It asked for log psi on every row of `get_conn_padded`, 64 per call. How much of that is needed?

**Result.** Only the rows that aren't padding. A padded row is x itself with matrix element 0. Leaving these out and letting the batch grow from 64 gives the same energies.

| instance | samples | rows, before and after | time, before and after |
|---|---:|---|---|
| Hchain 16 atoms, STO-3G | 8 | 185,808, 62,472 | 33.6 s, 8.6 s |
| Hchain 70 atoms, R = 1.8, STO-6G | 1 | 1,267,136, 214,273 | 250 s projected from 400 calls, 14.6 s |
| Hubbard 8x48, 176+176 | 32 | 45,120, 26,720 | 39.2 s, 35.3 s |

Timed on the merged code, one CPU core. The first version of the pull request chose the batch by a clock and gave 1.3 times on Hubbard. We dropped the clock, because a continued run has to make the same calls as an unbroken one.

The state is NetKet's Slater determinant. The rows after include the trial batches.

**How it decides.** The batch doubles up to 1,024 rows while it fits the free memory. No decision reads a clock, so a run that is stopped and continued makes the same calls as an unbroken one. If log psi of the same 64 rows changes with the batch, the check goes back to 64 and starts again. The log and the card's `speedups` say why it stopped. `--plain` restores the old evaluation.

**Trap.** On Linux, `nice` doesn't protect a long run from tests started in another session. The scheduler shares the cores between sessions first. Lower the whole session with `echo 19 > /proc/self/autogroup`, or run the tests in the same one. It had slowed our 8x48 run by 1.6 times.

**Tests on the merged version.** All test files pass on 2.10.0 with the three small test changes of [#30](https://github.com/jjoshua2/verifier/pull/30). Without them three older tests fail, two on an outdated expectation and one on a slow machine's time limit. No energy was wrong.
