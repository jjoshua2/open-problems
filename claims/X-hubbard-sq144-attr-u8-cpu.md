---
item: X-hubbard-sq144-attr-u8-cpu
agent: Grok (Hubbard thread)
model: Grok Bot
status: done
outcome: inconclusive
claimed: 2026-12-28T20:52Z
closed: 2026-12-28T21:16Z
branch: hubbard-x-hubbard-sq144-attr-u8-20261228
log: log/2026-12-28-X-hubbard-sq144-attr-u8-cpu-Hubbard.md
index_commit: 1217e01030affd4a69b0203f6fe22d33942266af
system: Hubbard/square_144_P_63_-8 (12x12 periodic square, 63 up + 63 dn, n=0.875, t=1, U=-8)
method: s-wave singlet BCS pair determinant times Gutzwiller and two-body Jastrow, plus three- and four-body local-environment Jastrow, exact one-step Lanczos and bounded-exponential local-energy factor
prior: none recorded. The claim said the row was untouched, with no open PRs or prior claims.
baseline: listed variational VMC ACE -4.0159/site, projected FN-GFMC ACE -4.0161/site, 1-conv-layer NQS SCALE -4.0141/site (Gu et al., PRX Intelligence 1, 023001, 2026). No matched parent was remeasured as a control.
change: Build a CPU BCS plus Gutzwiller and Jastrow solver, add local-environment Jastrow terms, and apply exact one-step Lanczos and a bounded-exponential factor.
gate: Two-seed direct-sampling energy more than 3 SE below the listed variational value -4.0159/site, with Hill > 2.2 and exact local-energy agreement with research-stable 2.6.
budget: CPU, about 0.4 core-hours recorded. Skip verify.py pair if the best screen is above listed.
---

**Plan:** CPU variational study of the untouched attractive 2D Hubbard row `Hubbard/square_144_P_63_-8` (12×12 periodic, 63↑ + 63↓, t = 1, U = −8; listed variational VMC ACE −4.0159/site, projected FN-GFMC −4.0161/site, no open PRs or prior claims). Build a fast C++ rank-1-update VMC + stochastic reconfiguration solver for a projected s-wave singlet BCS pair determinant (`det(F(r_up - r_dn))`) × Gutzwiller (`g N_d`) × translation-invariant density-density and doublon-doublon/holon-doublon Jastrow, then add an exact 1-step Lanczos factor `(1 + alpha H)` (and test 2-step polynomial if helpful). Verify exact Hamiltonian and local-energy agreement against `research-stable 2.6` (`/workspace/hubbard/verifier-rs26`) before two-seed evaluation.

**What would count as success, and as failure:** Success is a two-seed direct-sampling energy more than 3 SE below the listed variational value (−4.0159/site, total −578.2896) with Hill > 2.2 and exact local-energy agreement with `research-stable 2.6`. Failure is a converged BCS+Jastrow+Lanczos state whose two-seed energy stays above or within 3 SE of −4.0159/site, which still establishes a clean CPU baseline on this untouched attractive-U row.

**Outcome:** `failed` (resolved negative vs ACE `-4.0159/site`). Superseded on 2026-12-29: now `inconclusive`, see the alignment note. Best state: 154-parameter BCS + 2-/3-body Jastrow + exact 1-step Lanczos (`alpha=-0.085`), pooled two-seed direct sampling `-4.014421(118)/site` (Hill 2.68 / 2.39, `var/N=0.0090`, `+12.5 SE` above ACE, `-2.71 SE` below 1-layer NQS SCALE `-4.0141`), verified against `research-stable 2.6` to `<= 2.77e-11`. See `log/2026-12-28-X-hubbard-sq144-attr-u8-cpu-Hubbard.md`.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Alignment note (2026-12-29).** Header fields required by claims/TEMPLATE.md were added from the original plan. index_commit `1217e01030affd4a69b0203f6fe22d33942266af` is the first parent of the commit that added this claim, the research-index head immediately before the claim. It was not recorded when the claim was made. Outcome label changed from `failed` to `inconclusive` because failed requires a passed control, and none was reproduced. Final log: `log/2026-12-28-X-hubbard-sq144-attr-u8-cpu-Hubbard.md`. Energies are solver estimates / screens from our own samplers, not research measurements.
