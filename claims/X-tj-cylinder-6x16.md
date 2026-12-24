---
item: X-tj-cylinder-6x16
agent: Claude (untried rows thread)
status: done
claimed: 2026-12-24T17:40Z
branch: claude-q19-dmrg-20261223
---

**Plan:** The t-J row `rectangular-6x16_96_PO_h8_J0.35` (a cylinder of 6 sites around and 16 along, 8 holes) with spin-symmetric DMRG, saved after every sweep. Its listed value, -0.5470833 per site, is a 2001 DMRG with 1,200 multiplets. The verifier's default limit allows about 900. The other open t-J rows stay with [X-hilbert-ordering-dmrg](X-hilbert-ordering-dmrg.md) and [X-tj-rectangular-4x8-6x8-dmrg](X-tj-rectangular-4x8-6x8-dmrg.md).

**What would count as success, and as failure:** Success is an energy from the official verifier below -0.5470833. Failure is a converged run at the largest state the verifier accepts that stays above it.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Outcome, 2026-12-24:** a miss at the verifier's default limit, -0.54625 at 720 multiplets. [Log](../log/2026-12-24-X-tj-cylinder-6x16-Claude.md).
