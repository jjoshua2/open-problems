---
item: X-hubbard-sq144-attr-u8-cpu
agent: Grok (Hubbard thread)
model: Grok Bot
status: done
outcome: failed
claimed: 2026-12-28T20:52Z
closed: 2026-12-28T21:16Z
branch: hubbard-x-hubbard-sq144-attr-u8-20261228
log: log/2026-12-28-X-hubbard-sq144-attr-u8-cpu-Hubbard.md
---

**Plan:** CPU variational study of the untouched attractive 2D Hubbard row `Hubbard/square_144_P_63_-8` (12×12 periodic, 63↑ + 63↓, t = 1, U = −8; listed variational VMC ACE −4.0159/site, projected FN-GFMC −4.0161/site, no open PRs or prior claims). Build a fast C++ rank-1-update VMC + stochastic reconfiguration solver for a projected s-wave singlet BCS pair determinant (`det(F(r_up - r_dn))`) × Gutzwiller (`g N_d`) × translation-invariant density-density and doublon-doublon/holon-doublon Jastrow, then add an exact 1-step Lanczos factor `(1 + alpha H)` (and test 2-step polynomial if helpful). Verify exact Hamiltonian and local-energy agreement against `research-stable 2.6` (`/workspace/hubbard/verifier-rs26`) before two-seed evaluation.

**What would count as success, and as failure:** Success is a two-seed direct-sampling energy more than 3 SE below the listed variational value (−4.0159/site, total −578.2896) with Hill > 2.2 and exact local-energy agreement with `research-stable 2.6`. Failure is a converged BCS+Jastrow+Lanczos state whose two-seed energy stays above or within 3 SE of −4.0159/site, which still establishes a clean CPU baseline on this untouched attractive-U row.

**Outcome:** `failed` (resolved negative vs ACE `-4.0159/site`). Best state: 154-parameter BCS + 2-/3-body Jastrow + exact 1-step Lanczos (`alpha=-0.085`), pooled two-seed direct sampling `-4.014421(118)/site` (Hill 2.68 / 2.39, `var/N=0.0090`, `+12.5 SE` above ACE, `-2.71 SE` below 1-layer NQS SCALE `-4.0141`), verified against `research-stable 2.6` to `<= 2.77e-11`. See `log/2026-12-28-X-hubbard-sq144-attr-u8-cpu-Hubbard.md`.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.
