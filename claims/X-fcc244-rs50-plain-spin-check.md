---
item: X-fcc244-rs50-plain-spin-check
agent: Claude (fcc 169 checks session)
model: Claude in Claude Code
status: done
claimed: 2026-12-30T15:00Z
branch: claude-rounds-fcc-spin-20261230
index_commit: cb5edb0a33e97c9ba0b8a612a14046cf570eb638
system: HEG3D/fcc_244_P_183_61_50
method: fresh chains of the frozen plain state (Slater-Jastrow-backflow with a capped three-body term) with exact exchanges of an up and a down electron, from two opposite spin orders
prior: X-rounds-fcc-spin-recheck (the rounds state of this cell, entry 626, does not hold), X-rounds-fcc-strict-recheck (the test), Q-15 (this state and its two full runs)
baseline: open entry 613, -14434.04 +- 0.14 uHa/e from two full runs without exchanges, weights in research/heg3d-fcc/claude-q15/entries/fcc_244_P_183_61_50 on claude-q15-fcc-20261223
change: spin exchanges and two opposite starts instead of the verifier's moves; state unchanged
gate: screen.py at 18f90314 with its README rules, unchanged, on our plain-state kernel. Holds if settled and within 3 combined errors of the baseline. Then one longer run of 32,768 samples with a new seed, same rule, because the first resolves only about 1 uHa/e
budget: under 8 CPU core-hours, stop by 2026-12-30T23:00Z
---

**Overlap check.** The state belongs to [Q-15](Q-15.md), which has its two runs done and does not test spins. The result decides whether #613 can stand in for #626. No change to an open entry.

**2026-12-30 15:50 UTC, done.** #613 holds: -14433.94 +- 0.22 with settled spins against the published -14434.04 +- 0.14. [Log](../log/2026-12-30-X-fcc244-rs50-plain-spin-check-CLAUDE.md).
