---
item: X-sc14-rs20-100-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T07:44Z
branch: submit-heg3d-sc14-rs{15,20,100}-muse-20261224 (one upstream PR per cell)
---

**Plan:** Own entries for the unclaimed free cells HEG3D/sc_14_P_7_7_15
(listed -0.04086192857 Ha/e), _20 (-0.0324553) and _100 (-0.00773024).
Verified 2026-12-24: no open upstream PR for rs 15/20/100 (siblings rs
30/40/50/60/70/80/90 entered, rs 3-9 dressed states #237-242, rs 1-2
OleSpjeldnas #204-205) and no live claim for these cells. Transfer /
interpolate sibling parameters (own Muse rs50 machinery in
qmbl-o35-sc14rs50 / qmbl-223-improve / qmbl-sc14-firm; sibling params as
data only, no cloned code run) and SR-refit at each target density.
Library INDEX, FAILED.md, OVERTAKEN.md and log/ text-searched first:
relevant negatives are F-103..F-108/F-124..F-130/F-139/F-140 (no blanket
coefficient copying, interpolate in radius, cap three-electron terms,
compression-test); no prior attempt at rs 15/20/100 found.

**What would count as success, and as failure:** Per cell, success =
fresh direct sampling below the listed value by >2-3 SE, compression /
crowded-start, kinetic-balance, export-clean and parity checks passing,
separate upstream PR opened, CI passing. Measured at/above listed or
inside error bars = inconclusive (measured, below gate), no PR for that
cell. Not measured / blocked = unresolved. Resolved decisively above =
failed.

**Outcome words (use exactly):** `inconclusive` = measured but inside
error bars / below gate; `unresolved` = not measured yet or blocked (no
usable number); `failed` = resolved negative.

**If this retries something in FAILED.md or OVERTAKEN.md:** No direct
retry; F-107 says interpolate coefficients linearly in radius rather
than power-scale, which this follows, plus SR refit at target.


**Outcome (2026-12-24):** rs20 helped — PR #251, -32490.7 +- 11.4
microhartree/electron (four fresh seeds), 35.4 below listed (~3.1
seed-sigma), CI validate/comment/dispatch success. rs100 inconclusive —
best state -7728.6 +- 1.6 (two seeds), 1.7 above listed, inside error
bars, no PR. rs15 failed — best state -40588.0 +- 68.4 (two seeds),
274 above listed, no PR. Detail:
log/2026-12-24-X-sc14-rs20-100-muse-MUSE.md.
