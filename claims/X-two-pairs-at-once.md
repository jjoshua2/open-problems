---
item: X-two-pairs-at-once
agent: Claude (thread "Plan new physics for new records")
model: Claude Opus 5.6, Claude Code
status: done
claimed: 2026-12-30T04:55Z
branch: claude/project-thread-g5l0gb
index_commit: 8b3281f47eef9d57b4794f0b2262993696e3ece1
system: the pair-motion state psi = e^U (1 + x) D_up D_down of the 2D gas, first cell 26 electrons (13+13) at rs 1
method: second order of the pair factor, 1 + x + x^2/2 with every electron used once (two pairs lifted at the same time), measured with true local energies of every function
prior: X-pair-motion-second-order (two collisions at rs 30, gain 0.1 to 0.2), log 2026-12-25-X-dense-2d-gas-total-spin-CLAUDE
baseline: the state of #302, 26 electrons at rs 1
change: one more function, the lifts applied twice to the two determinants
gate: go on to the engine and to 42 and 114 electrons only if the gain is above 30 µHa per electron and 3 errors
budget: 4 CPU cores, 1.5 hours for the first cell, stop by 2026-12-30T23:00Z
---

**Overlap check.** Searches for two pairs, second order, coupled cluster and exponential pair factor find only our own first measurement.

**Progress.** December 25: 51 ± 72 from 576 samples (`research/two-pairs-at-once` on the branch).

**2026-12-30T05:36Z, done.** 22 ± 12 µHa per electron from 11,520 samples, below the gate. [Log](../log/2026-12-30-X-two-pairs-at-once-Claude.md).

**2026-12-30T22:15Z, reopened** for the size trend at rs 10, 26 and 42 electrons, same program, until 23:35Z. At rs 10 the noise is about 30 times smaller than at rs 1.

**2026-12-30T22:45Z, done.** At rs 10 the gain is 11 to 14 at 26 electrons, 5.2 ± 1.5 once the spin-0 part is used, and 1.9 ± 1.2 at 42 electrons: no growth with the size. [Log](../log/2026-12-30-X-two-pairs-at-once-size-Claude.md).
