---
item: X-heg-shapetransfer64
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2027-01-01T17:21Z
branch: codex/heg-dilation33
index_commit: 263565cc279bcc0f2c53a61ed68da17bb3461635
system: HEG2D polarized triangular research torus N64 rs33 final twists 10 and 11 with N128 donor
method: Transfer only radial triangle coefficients by shape with local kinetic projection and compare an independent 64 fit on the same density response
prior: Q-06, F-033, V-096, X-heg-shape33, X-heg-response33, X-heg-strong33, X-heg-dilation33, X-heg-share33
baseline: Frozen 64 Shared from fd2b88eda69bc9341508aa7c2710e8f04dd641a3. Earlier local gap +1.837 ± .207 µHa/e. N128 combined Shape gap +.435 ± .138.
change: Keep same intensive 1/(12N²) normalization and copy 128 shape coefficient by sorted radial bin, zero for missing bins. Remove components along older density directions in the target metric. Compare no shape, transferred and target-refit steps on the same refitted Fourier core.
gate: For a transfer win require at least .03 µHa/e above the refitted core and three larger chain or block errors on fresh equal-twist chains. Compare to the independent shape refit with paired covariance. Preserve any failed predictions.
budget: Four pinned CPUs 16,18,20,26 nice 19 only. 10 GB total and no GPU. Stop by 22:29 UTC including reporting. Aim for two fresh batches with independent direct confirmation and longer runs if headroom permits.
---

Codex owns fits and fresh measurements. Shape transfer predicts a positive gain on both phases, not equality of gap. 64 Local banks 0 and 1 provide training forces. Carry 2 provides only a calibration metric. Local 2 serves as a screen. Absolute energies previously public, off-star transfer untested. Keep all comparisons research-only, no QMBL scorer.

**2027-01-01 19:10 UTC.** Two fresh direct batches from d7d6ed936295aa8c2ea7490f5b8b73afe3e58127. The frozen coefficient transfer saved .080 ± .006 G and .115 ± .008 C in the paired estimator relative to Core. The target refit saved another .042 ± .005 G and .041 ± .005 C. Midpoint missed its gate. Preserving batch 2 G10 time and C10 start warnings. Repeat both arms on independent seeds with unchanged settings. Research torus only.

**2027-01-01.** Completed and confirmed the positive transfer on both phases, with a larger refit saving and no midpoint win. 84932ce6186c2fb2bcf202e409e5907cbb2b189e. See the [experiment log](../log/2027-01-01-X-heg-shapetransfer64-Codex.md).
