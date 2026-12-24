---
item: X-114b1-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T05:15Z
branch: muse-heg2d-114b1-20261224
---

**Plan:** HEG2D/square_114_P_57_57_1 (listed Tanatar-Ceperley SJ -0.19825 Ha/e, no open entry found; UNTRIED.md names 114 rs1 free). Start from the N-07 refitted 114 rs5 layer state (PR #97 state, c5_5 coefficients), physically rescale to rs1, sample directly with N07 kernels, refit pair/shell/layer/backflow + bounded three-electron term at rs1 by linear method rounds, crowded-start test for the three-electron term (cap per electron if needed). Library INDEX searched (tangent-residual-screen); FAILED F-131 (raw parameter copying / long density jump) and F-148 (uncapped three-electron crowding) noted: this starts from same-N sibling density and refits at target, and crowding is a gate.

**What would count as success, and as failure:** Success: fresh direct energy >3 SE below listed -198250 uHa/e, two seeds, R-hat<1.01, no stuck chains, compression maps + crowded starts pass, parity/export clean; then submit own upstream PR. Failure: resolved above listed or failed gate. Inconclusive = measured inside error bars/below gate; unresolved = not measured/blocked.
