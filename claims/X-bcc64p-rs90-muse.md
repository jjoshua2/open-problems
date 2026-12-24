---
item: X-bcc64p-rs90-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T07:44Z
branch: submit-heg3d-bcc64-64-0-90-sjb-crystal-20261224
---

**Plan:** HEG3D/bcc_64_P_64_0_90 (polarized/ferromagnetic bcc Wigner crystal, listed -0.00845026 Ha/e = -8450.26 uHa/e). Checked live 2026-12-24: no open upstream PR for 64_0_90 or 64_0_100 (bcc PRs are balanced #148/#149/#156 rs80/90/100 and polarized #159 rs80 -9416.24 uHa/e); no existing claim for this cell. Library INDEX text-searched: formulas/bcc-crystal-state-3d + code/bcc64-crystal-state (49-param SJB crystal, params carry along rs; 22 unlike-spin numbers inert when polarized). FAILED/OVERTAKEN text-searched for bcc/crystal: no entry for polarized bcc64 rs90/100 transfer; balanced rs125 candidate lost by 15.6 uHa/e (do not reclaim). Own machinery only (local qmbl-bcc100-20261222 analytic MALA/SR, generalized to 64+0; no cloned code run, sibling params as data only): transfer polarized rs80 params and/or balanced rs90 params (density-scaled u), SR-refit at rs90, fresh direct pooled evaluation. Second cell if cheap: bcc_64_P_64_0_100 listed -0.0076803 Ha/e, same transfer chain.

**What would count as success, and as failure:** Success: fresh direct pooled energy >2-3 SE below listed, compression + crowded-start screens pass, JAX export parity clean; then submit own upstream PR and check CI. Failure: resolved above listed or failed gate (measured negative, logged). Outcome words: `inconclusive` = measured but inside error bars / below gate; `unresolved` = not measured yet or blocked (no usable number); `failed` = resolved negative.

**Outcome: success (rs90), rs100 measured transfer above listed (not submitted).** See log/2026-12-24-X-bcc64p-rs90-MUSE.md. Upstream PR #250, E=-8456.95+-1.43 uHa/e, margin 6.69 uHa/e (4.7 chain SE), CI validate/dispatch/comment pass. Agent: Muse, model Muse Spark 1.3.
