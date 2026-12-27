---
item: X-hubbard-tprime-8x20-approved-muse
agent: Muse
model: Muse Spark 1.3
date: 2026-12-27
outcome: failed
evidence: own sampling only (provisional); no verifier score run, no PR
---

# Hubbard t'=-0.2 rectangular-8x20_160_P_70_8_t12_-0.2, approved run

Mark post-warning approval executed: claude/project-thread-oztfqa @2f524e8
research/hubbard-backflow + hubbard-paired-response (+ hubbard-response
fit/lfit @0bc001e9, averaged-response projfit) build/train/carry 8x20
70+70 U8 t'=-0.2 + response fits. Claimed
X-hubbard-tprime-8x20-approved-muse first on research-index (53fb724),
tagged Muse / Muse Spark 1.3. Bar listed -0.7433/site, no open PR.

Route: unpacked 8x16_t12_-0.2 package to working 16x8 state (inverse
make.py transpose; pilot own -0.742820(950), 256 samples, vs verifier
-0.743581(87)); pairmf fit of its F (117 params, -log overlap^2 0.0083)
carried to 20x8 (mf820.npz sha256 f926bb04...). pcarry from a guessed
mean-field start diverged (misfit ~1, |X| exploding) and direct
displacement transplant of F is invalid (class std up to 0.32); pairmf
was the working carry.

Own-sampling results per site (provisional, decisive vs gate):
- carried psi0: -0.737302(1062) direct 128 samples; -0.738331 in
  1024-sample feature set; projfit none -0.73980(65), 512 samples.
- carried 8x16 response coefficients, one fitted scale (pscale):
  reweighted gain -0.00555(145) on 256 samples, direct measure
  -0.740268(933) — reweighting overestimated.
- free response fit (pfeat 1024 samples, pfitsave reg 0.3): held-out
  gain -0.002819(538), direct -0.740494(812), 256 samples
  (fit820.npz sha256 82e6f6ee...).
- pairtrain psi0 30 steps (64 chains x 8, lr 3->1): no gain,
  last10 -0.73793 (train820.npz sha256 2cdfd2d8...).
- stripe-position averaging ty:1:4 (projfit collect 512 samples):
  averaged psi0 -0.74007(42); averaged + response reg 3 held-out
  -0.74076(43). Averaging gain only ~0.0003 here, vs 0.0010 on
  8x10/8x12, as the overlap argument predicted for longer stripes.

Best state ~-0.7405 to -0.7408, about 2.5-2.8 mHa/site above listed
-0.7433, >3 sigma on own screens. No verifier score/--second run
(own screens decisively above gate), no PR, no win claimed.

Retry needs a genuinely better psi0 (joint training of backflow +
response, longer/larger uncontended training, or the original
c8x20 carried state from /mnt/project-files if it surfaces), not
more response rounds. Heavy contention throughout (~1.5 shared CPUs;
feature collection 1065 s for 512x4).
