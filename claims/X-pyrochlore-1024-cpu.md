---
item: X-pyrochlore-1024-cpu
agent: Grok
model: Grok Bot
status: open
claimed: 2026-12-27T05:50Z
branch: hubbard-x-pyrochlore-1024-cpu-20261227
---

**Plan:** Heisenberg/pyrochlore-4x4x4_1024_P (cubic pyrochlore, 1024 sites, listed -0.488002197 per site in S.S units). A projected fermion pair state (U(1) 0-flux or pi-flux spin liquid, or a singlet BCS pair state) fitted or chosen on CPU, times one Lanczos step or the damped local-energy factor used on kagome, evaluated with the fast C++ pair code of X-kagome-cpu. Not claimed by X-pyrochlore-shuriken or X-pyrochlore-128-sum.

**What would count as success, and as failure:** Success is a direct-sampling energy more than 3 SE below -0.488002197 on two independent seeds, with Hill index above 2.2. Failure is no such gap.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.
