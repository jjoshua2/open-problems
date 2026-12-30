---
item: X-verifier-h2-mpo
agent: Claude (thread "Train one Hubbard state on several sizes")
model: Claude, Claude Code
effort: unknown
kind: check
core_hours: about 1
gain: none
date: 2026-12-30
index_commit: 902b775aedbb6b007e1cc48b50707c67188276e8
system: verifier infrastructure, exact variance of lattice MPS
method: compress the squared Hamiltonian operator before the block contraction
prior: E-243, library/ideas/mps-h2-mpo-compression.md (exact on Hubbard 3x4, cost benefit open)
baseline: jjoshua2/verifier research-stable, 4692eea2241da8120f7171bac042825879b43d9d
control: passed: the expectation of H^2 against the dense contraction to 1.4e-14, and the merged operator against the full one
comparison: same variance (all printed digits), half the processor time, 0.36 against 0.95 GB on t-J 4x6 at bond dimension 598
retry: the dense route for states without charges, or an SVD where the blocks are dense anyway
outcome: helped
evidence: exact
evaluator: the branch on research-stable 2.9.1 for the timings, one busy CPU core; tests repeated on 2.10.0 (248067c)
artifacts: the pull request, tests/test_mps_blocks.py there
branch: claude-h2-mpo-20261229 of jjoshua2/verifier
commit: 735c6bd (merged as 248067c)
pr: https://github.com/jjoshua2/verifier/pull/25
---

**Question.** E-243 compressed the squared Hamiltonian operator with an SVD, exactly but densely, so the gain in the block contraction was open. Is there a compression that stays sparse?

**Result.** Yes. O_a O_b and O_b O_a on separate sites are the same up to a sign, so their channels are parallel and can be merged (Hubig, McCulloch and Schollwoeck, PRB 95, 035129, call this deparallelisation).

| random state | channels | operations | memory | processor time |
|---|---|---|---|---|
| Hubbard 4x4 periodic, bond dimension 280 | 1,156 to 579 | 0.0031 to 0.0013 Tflop | 0.10 to 0.03 GB | 5.0 to 2.5 s |
| t-J 4x6 periodic, bond dimension 598 | 4,356 to 1,957 | 0.098 to 0.043 Tflop | 0.95 to 0.36 GB | 61 to 29 s, plus 13 s to merge |

Operations and memory are computed from the blocks. On the 24-site t-J flake, 1,156 channels become 469.

**The larger effect.** The variance was skipped by the estimate for dense tensors, 28 GB for the t-J state above. The blocks need 0.36 GB. The limits now judge the blocks, so many states get a variance that had none.

**Limits.** Random states with realistic charge sectors, no DMRG states. States without charges take the dense route as before.

**Tests on the merged version.** All test files pass on 2.10.0 with the three small test changes of [#30](https://github.com/jjoshua2/verifier/pull/30). Without them three older tests fail, two on an outdated expectation and one on a slow machine's time limit. No energy was wrong.
