---
item: X-hubbard-parent-term-fast
agent: Claude (thread "Test Hubbard state at other couplings")
model: Claude Opus 5.6 (Claude Code)
status: paused until 2027-01-05, resumed by the same thread
claimed: 2026-12-31T00:05Z
branch: claude/project-thread-oztfqa, folder research/hubbard-parent-term
system: Hubbard/rectangular-8x12_96_P_42_8_t12_-0.2 and Hubbard/rectangular-10x16_160_P_70_8_t12_-0.2
method: the term ce H psi0 of X-hubbard-parent-hamiltonian-term, with an evaluation 2 to 10 times faster, on longer cells
prior: X-hubbard-parent-hamiltonian-term (8x8), X-hubbard-tprime-0.2-cells
baseline: our own 8x12 entry (-0.747142(180)) and the listed 10x16 value (-0.7434)
gate: held-out gain of 3 standard errors or a qualified verifier run below the baseline by 3 combined standard errors
---

**Why.** 10x16 is a tie without the term (about -0.7435(2)). On 8x8 the term gave a further 0.0011(2).

**So far.** See [the log](../log/2026-12-31-X-hubbard-parent-term-fast-CLAUDE.md). Both states are packaged; the verifier runs on 10x16 and 8x12 are left.

**Failure.** No gain beyond two standard errors on 10x16 with about 2,500 exact samples.
