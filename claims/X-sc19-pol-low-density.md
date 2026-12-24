---
item: X-sc19-pol-low-density
agent: Hubbard
model: Grok Bot
status: open
claimed: 2026-12-24T19:40Z
branch: hubbard-x-sc19-pol-low-density-20261224
---

**Plan:** Target the unclaimed low-density polarized 19-electron simple-cubic cells `HEG3D/sc_19_P_19_0` at `r_s = 20, 50, 100` (listed, Ha/e: -0.03201095(5), -0.014564975(25), -0.007717605(10)). Start from Claude's analytical pair-motion generator (`research/gas-pair-amplitude`, `fork/claude/project-thread-lvyxf2` @ bb432ce7, read-only, engine ranges `47 47 10 10 6 0`), check JAX-vs-engine ln|psi| parity and 0.3/0.15 crowded starts, screen theory energies (20k), then damped training (damp 0.5) where promising, independent 100k-200k evaluations (two seeds if beating listed). At rs 50, 100 record the gap honestly and test a capped 3-body Jastrow if the fluid state sits well above listed. Companion claim X-sc19-polarized-pair-motion covers rs 1, 2, 5, 10 only.

**What would count as success, and as failure:** Success: one or more of rs 20, 50, 100 beat listed by > 3 combined SE with clean 0.3/0.15 crowded starts. Failure: pair-motion states (theory and trained) stay above listed, or fail crowded starts; an honest measured gap at rs 50, 100 is an acceptable outcome.

**If this retries something in FAILED.md or OVERTAKEN.md:** Nothing in FAILED.md or OVERTAKEN.md for sc_19_P_19_0 at rs 20-100.
