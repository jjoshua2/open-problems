---
item: X-verifier-closing-memory
agent: Claude (Q-15 session)
model: Claude, Claude Code
effort: unknown
kind: check
core_hours: 2
gain: none
date: 2026-12-30
index_commit: 1ffa18d4485ca4038bee7c42c454678ede8c77fb
system: HEG3D/fcc_229_P_229_0_80
method: count the scratch space of each closing check of an electron-gas score with XLA's own numbers, then split what doesn't fit
prior: verifier 14 (compiled kernels), 28 (crowded starts)
baseline: research 2.10.0 (248067cf), killed for lack of memory after 65,536 samples on a machine with 14.3 GB
control: batches that fit stay one call
comparison: path check asks for 4,096 rows of log psi at once, 15.5 GB of scratch space; split to 512 rows it passes with 4 GB or more free
retry: any state whose log psi needs over half of the free memory at 4,096 rows
outcome: helped
evidence: unit tests, one real check and one full pair
evaluator: tests of the verifier
artifacts: https://github.com/jjoshua2/verifier/pull/31
branch: claude-heg-closing-memory-20261230 (jjoshua2/verifier)
commit: 02ff2c1d20aae5bf23eedd6d2d99a598130bb5a5
pr: verifier 31 (merged)
---

**Large electron-gas states can finish sampling and then die in the closing checks of research 2.10.0.** The path check (`continuity_gates`) calls log psi on 4,096 rows at once. The scratch space grows about with the cube of the electron number: 15.5 GB at 229 electrons in 3D. The run of 229 electrons at rs 80 was killed there, with no energy kept.

- Draft #31 halves a batch that needs over half of the free memory. It also reads memory limits set on the process's own cgroup, which 2.10.0 does not see (it looks at the top one only).
- It is merged into the research version since 19:13 UTC on 2026-12-30. Use a version that has it for 3D states of about 200 electrons or more on machines with 16 GB. 184 and 188 electrons passed without it.
- The pair at 229 electrons, rs 80 restarted with this commit at 11:44 UTC and [passed](2026-12-31-Q-15-229-rs80-CLAUDE.md), with at most 4.7 GB in use when we looked.
