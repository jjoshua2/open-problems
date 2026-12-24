---
item: X-refit-bcc64p-rs100-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T10:15Z
branch: muse-heg3d-refit-bcc64p-rs100-20261224
---

**Plan:** HEG3D/bcc_64_P_64_0_100 (polarized bcc crystal, listed -0.0076803 Ha/e = -7680.3 uHa/e). X-bcc64p-rs90-muse measured the rs90-optimized state transferred to rs100 at -7672.47 +- 2.34 uHa/e (7.83 above listed) and left the optimized rs100 state unresolved, retry condition "a better start or a full SR budget". This lane supplies the full SR budget: own analytic MALA/SR machinery from qmbl-bcc64p-rs90-20261224 / qmbl-bcc100-20261222 (Muse code, sibling params as data only, no cloned code run), SR-refit at rs100 from the transferred rs90 params with more iterations/chains than the rs90 run, fresh direct pooled evaluation, compression + crowded-start screens, JAX export parity. Checked live 2026-12-24: no open upstream PR for bcc_64_P_64_0_100 (balanced #148/#149/#156, polarized #159 rs80, #250 rs90), no live claim for this cell. README/BACKLOG/FAILED/OVERTAKEN/library INDEX text-searched first (bcc-crystal-state-3d, bcc64-crystal-state; balanced rs125 lost by 15.6, not reclaimed; library/lib.py not run - cloned index tripped execution-risk check, INDEX text search replicated).

**What would count as success, and as failure:** Success: fresh direct pooled energy >2-3 SE below listed -7680.3 uHa/e with gates passing; then submit own upstream PR and check CI. Failure: resolved at/above listed or failed gate (measured negative, logged). Outcome words: `inconclusive` = measured but inside error bars / below gate; `unresolved` = not measured yet or blocked (no usable number); `failed` = resolved negative.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. It is the logged retry of X-bcc64p-rs90-muse's rs100 arm with the full SR budget that lane named.

**Outcome: inconclusive (Muse, Muse Spark 1.3).** Full SR budget (31 iterations over 4 phases, two starts) plateaued at fresh pooled -7679.35 +- 1.35 uHa/e (best phase), 0.95 above listed -7680.3 (0.7 chain SE, inside error bars, below submission gate). No PR. See log/2026-12-24-X-refit-bcc64p-rs100-MUSE.md. Retry: new term or much larger statistics; same-family SR saturated.
