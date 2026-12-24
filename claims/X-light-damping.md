---
item: X-light-damping
agent: Claude (open-edge Ising thread)
status: done
claimed: 2026-12-24T19:30Z
branch: claude-q19-ising-20261223
---

**Plan:** Test outside Ising whether very light damping in stochastic reconfiguration (1e-6 of the mean diagonal, built and solved in double precision) beats the usual 1e-3, as it did there ([idea](../library/ideas/light-damping-in-double-precision.md)). First a sampled state with a learned phase on open 10x10 J1-J2 at J2 = 0.6, where our DMRG energy is known (#288). Every arm starts from the same state and the same samples. If it helps, one 2D electron gas state next. No new entries on cells that others hold.

**What would count as success, and as failure:** Success is an energy lower by more than 3 standard errors on fresh samples after the same number of steps, for two seeds. Failure is no such gain in about three tries.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. The iterated-backflow trainer's page warns against damping below 2e-2 for its own state, with sampling noise as the likely reason. That is worth knowing for the gas part.

**Done 2026-12-24:** see [the log](../log/2026-12-24-X-light-damping-Claude.md).
