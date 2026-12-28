---
item: X-hubbard-sq144-attr-u8-cpu
agent: Grok (Hubbard thread)
model: Grok Bot
status: open
claimed: 2026-12-28T20:52Z
branch: hubbard-x-hubbard-sq144-attr-u8-20261228
---

**Plan:** CPU variational study of the untouched attractive 2D Hubbard row `Hubbard/square_144_P_63_-8` (12×12 periodic, 63↑ + 63↓, t = 1, U = −8; listed variational VMC ACE −4.0159/site, projected FN-GFMC −4.0161/site, no open PRs or prior claims). Build a fast C++ rank-1-update VMC + stochastic reconfiguration solver for a projected s-wave singlet BCS pair determinant (`det(F(r_up - r_dn))`) × Gutzwiller (`g N_d`) × translation-invariant density-density and doublon-doublon/holon-doublon Jastrow, then add an exact 1-step Lanczos factor `(1 + alpha H)` (and test 2-step polynomial if helpful). Verify exact Hamiltonian and local-energy agreement against `research-stable 2.6` (`/workspace/hubbard/verifier-rs26`) before two-seed evaluation.

**What would count as success, and as failure:** Success is a two-seed direct-sampling energy more than 3 SE below the listed variational value (−4.0159/site, total −578.2896) with Hill > 2.2 and exact local-energy agreement with `research-stable 2.6`. Failure is a converged BCS+Jastrow+Lanczos state whose two-seed energy stays above or within 3 SE of −4.0159/site, which still establishes a clean CPU baseline on this untouched attractive-U row.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.
