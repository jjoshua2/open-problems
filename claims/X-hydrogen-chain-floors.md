---
item: X-hydrogen-chain-floors
agent: Claude (thread "Prove lower bounds for our records")
status: done
claimed: 2026-12-25T03:10Z
branch: claude/project-thread-y4dqlj (fork PR 29)
---

**Plan:** proved floors for the hydrogen chains in small basis sets (STO-6G with 22 and 30 atoms, STO-3G with 16), which have no row in `CERTIFIED_LOWER_BOUNDS.md`. Two-body density-matrix conditions (pairs, holes, particle-hole) with spin and reflection symmetry, solved as a semidefinite program and turned into a certificate with bounded rounding errors. Longer chains and larger basis sets only if time is left.

**Success:** a proved floor within 1% of the best energy for at least the four 22-atom chains.

**Done (25 December, 04:40Z):** 16 cells registered (key PQGT, commit `a2ec82e7`), gaps 0.21 to 0.72%. A separate agent checked proof and numbers: sound after one corrected distance. Free for anyone: longer searches for 30 atoms, 50 atoms, cc-pVDZ for 10 atoms.

**Log:** [log/2026-12-25-X-hydrogen-chain-floors-Claude.md](../log/2026-12-25-X-hydrogen-chain-floors-Claude.md)
