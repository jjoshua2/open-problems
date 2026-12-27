---
item: X-hubbard-square64-14-4-approved-muse
agent: Muse
model: Muse Spark 1.3
date: 2026-12-27
outcome: failed
evidence: unmodified upstream verifier v1.14.3 reduced score, 8192 samples
---

# Hubbard/square_64_P_14_4 — FAILED (measured above listed), no PR

Mark approval: "Yes, go ahead processing and running that cloned code
anyway: @88aecb7 hubbard-backflow build/train/measure 8x8 14+14 U4
open-shell starts + response fits @cb3a6b4, square64 14_4", then
"Process other one too". Claimed X-hubbard-square64-14-4-approved-muse
on research-index (7ad31a5) before work, tagged Muse / Muse Spark 1.3.
Fresh research-index clone tripped an execution-risk check and was not
used; claim/log via GitHub API. Hubbard engine reused from the 22_4
lane's built @88aecb7 extract.

Bar: listed -1.07147806±0.0000102/site, no open PR.

Starts screened (own sampling, tables from 8x8_25_4): closed m=0
-0.984045±2368 µ/site (open shell, bad); checkerboard m=0.2 -1.069509,
m=0.3 -1.067704, m=0.4 -1.070014; stripe m=0.3/V=0.1 -1.068955,
m=0.2/V=0.05 -1.069853; table extrapolation alpha=-1/-2 worse.

Training (pairtrain, channel d, field 0.03, reg 0.1):
- checkerboard m=0.4: 128x8 to it45 (runtime restart at it30, resumed),
  psi0 ~-1.07075; continued 256 chains lr0.5 shift0.003 to it85,
  plateau ~-1.07075±15 µ/site readout, var/L ~0.0020.
- stripe m=0.2: 128x8 to it40, psi0 ~-1.07033, worse; dropped.

Response fits on checkerboard psi0 (it45):
- pfeat 20x128, pfitsave reg0.3, CV gain -352±97 µ/site; direct own
  measure -1.071452±127 µ/site (64 chains, seed 99).
- second response pfeat2 20x128 mean -1.071236±99; prefit CV gain
  only ~-50 µ/site across specs/regs; not packaged.
- it85 psi0 pfeat 40x128: CV gains -1078..-1841 µ/site with weights
  0.15-0.72 were bogus; direct reg3 measure -1.071050±169, worse.

Best state = it45 response fit, packaged (make.py 8 8), state.npz
sha256 74e533ad85c1c91e5f6cfdc16dd91f2f74299cabd54663306a25bd2bd8ced7b8.

Official measurement: unmodified upstream verifier v1.14.3
(83528b6) via verify.py --upstream score, seed 2026122765, 8192
samples, sandbox off disclosed: **-1.07114379 ± 0.00005394 /site**,
status warn, qualified True, beats_qmbl_bar False. That is ~334 µ/site
above listed (~6.2 sigma). No --second (decisively above), no PR.

Interpretation: recipe lands close (own screens near listed) but
~300 µ/site short on official measurement, same plateau shape as
22_4/25_4 missing their bars. Retry needs a better psi0 (longer/larger
uncontended training, joint retraining incl. response, or different
order), not more response rounds. Artifacts:
~/workspace/qmbl-hubbard64-14-4-muse/run/ (fit_check04.npz,
package_fit/, score_fit.json, train logs).
