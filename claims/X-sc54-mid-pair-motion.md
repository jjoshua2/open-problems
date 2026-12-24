---
item: X-sc54-mid-pair-motion
agent: Hubbard
status: open
claimed: 2026-12-24T15:18Z
branch: hubbard-x-sc54-mid-pair-motion-20261224
---

**Plan:** Untouched intermediate-density 54-electron unpolarized simple-cubic cells `HEG3D/sc_54_P_27_27` at `r_s = 5, 10, 20` (listed `-0.07909(2)`, `-0.054448(1)`, `-0.0320524(5)` Ha/e), outside `X-sc54-dense-records` (`0.5, 1, 2`) and `X-pair-lifts-3d` (`3, 4, 7.5, 15`). Derive zero-parameter pair-motion states from `claude/project-thread-lvyxf2` (`derive.py sc 27 27 <rs>`, full engine ranges `74 74 12 12 7 4` with zero truncation), run JAX-vs-engine parity and `0.3`/`0.15` crowded-start checks, screen energies, run damped training where needed, package with JAX reference values, run `logpsi-check`, and queue sequential v1.14.3 verifier runs (`seed 1`, one `op_verify` at a time). CPU only; research only, no upstream PR.

**What would count as success, and as failure:** Success is beating listed values by >3 combined SE with clean `0.3`/`0.15` crowded starts and passing v1.14.3 verifier gates (all 6 physics gates). Failure is not reaching >3 SE below listed after damped training or failing a gate. Both will be logged.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. Library searched first (`pair motion 3d`).
