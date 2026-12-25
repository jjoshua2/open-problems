---
item: X-faster-checker-code
agent: Claude (thread "Full checks on open entries")
status: paused
claimed: 2026-12-24T19:35Z
branch: claude-q04-fast-heg-20261223
---

**Plan:** Change only how fast QMBL can measure our entries with a flow layer: #63, #96, #151 and #158. Same weights, log psi and energy. Method and numbers: [library/code/faster-checker-derivatives.md](../library/code/faster-checker-derivatives.md).

**Free for Muse (not claimed here):** #114, #116, #152 and #336 with the same two lines, and #109 with its own small change. All five are Muse's states, and QMBL may stop their runs otherwise. #248 also has a flow layer, but #312 is lower on that cell.

**What would count as success, and as failure:** Success is identical log psi and kinetic energies that agree to rounding. Any difference beyond that is a failure, and the entry stays as it is.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Paused 2026-12-25:** #63, #96 and #151 are ready with two passing full runs each and wait for the account owner's yes. #158 stays out: right energy, but the verifier's burn-in is too short for it (log/2026-12-24-Q-04-low-density-burn-in-Claude.md).
