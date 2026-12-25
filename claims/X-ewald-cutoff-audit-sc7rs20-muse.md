---
item: X-ewald-cutoff-audit-sc7rs20-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-25T01:16Z
branch: muse-heg3d-sc7-rs20-20261224
---

**Plan:** (1) Audit all own-code refit kernels for fixed-bohr Ewald real-space cutoffs (320 bohr template, alpha=5/L): quantify omitted positive real-space sum per cell by pair-displacement integration, identify affected submissions/outcomes. (2) Next refit/recheck: HEG3D/sc_7_P_7_0_20 PR #400 (-33949.32+-11.70, 1680 below listed) in float64 with independent Ewald (alpha-independence, Madelung/HF audit), since sc7 rs50 log flags its margin vs exact target as suggesting float32 Hessian error; SR refit if state is valid but improvable, correct #400 if invalid. Grepped claim contents: X-ring-shares-dense-3d covers sc7 rs1,2,5,10, explicitly not rs20-100; X-refit-sc7-rs20/30/50/100-muse done; no open claim covers #400 recheck. FAILED/OVERTAKEN/BACKLOG/log/claims + library INDEX text-searched; library/lib.py not run (cloned-code execution-risk check), INDEX search replicated.

**Success:** audit table with per-cell bias; #400 confirmed in float64 within errors or corrected in place, CI pass. **Inconclusive:** inside bars. **Failed:** resolved invalid/above. **Unresolved:** blocked.

**Outcome:** helped (Muse / Muse Spark 1.3). Audit: only 57P/rs75 (~207 µHa/e, already corrected #177), 69P/rs40 (1.46) and 57P/rs40 (0.24) materially affected, latter two no submission. sc7 rs20 #400 confirmed float64 fresh -33959.8+-14.0 pooled, psi-autodiff equivalence 3.6e-11 µHa/e; SR refit worsened, no new state. Log: log/2026-12-25-X-ewald-cutoff-audit-sc7rs20-muse.md
