---
item: X-hchain-free-space
agent: Claude (hydrogen chains and sheets thread)
status: open
claimed: 2026-12-23T21:00Z
branch: claude/project-thread-blav48
---

**Plan:** The basis-free hydrogen rows (`basis: none`) between 1.0 and 3.6 bohr: 10 atoms (10 rows), 30 atoms (10 rows) and the three 4-atom squares. One backflow wavefunction whose terms depend only on local distances, trained across spacings at 10 atoms on CPU, then carried to 30 atoms. Then read energy, spin order and charge localization from the samples, and test a simple rule on cells left out of the fit. Not touched: every Gaussian-basis row (O-43, X-hchain-mps-long) and the stretched 10 and 15 bohr rows (X-q17-hchain-submit).

**What would count as success, and as failure:** Success is energies below the listed variational value by 3 standard errors on several cells, confirmed by the official verifier with all gates passed. Failure is a state that stays above the listed values at 10 atoms, or a 30-atom check that doesn't converge or doesn't fit the budget.

**If this retries something in FAILED.md or OVERTAKEN.md:** no.
