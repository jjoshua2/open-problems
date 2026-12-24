---
item: X-refit-74b20-rounds-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: open
claimed: 2026-12-24T18:25Z
branch: muse-heg2d-refit-74b20-20261224
---

**Plan:** HEG2D/square_74_P_37_37_20 (upstream PR #98). Live check first: X-refit-74b20.md exists and is done (Claude, 2026-12-23); #98 no longer carries the layer-twice state (-46294.63 +- 16.69) but Claude's single-layer capped three-body refit, entrant -46295.52 +- 0.67 uHa/e, head 0a19fea, pin 14bf3ab. So this is not a duplicate first refit: run further capped three-body SR/linear-method rounds starting from the current packaged coefficients (data only), own-code evaluator/sampler in pre-transport coordinates with exact log|det DF| (adapted from Muse model74 machinery; cloned state.py read as text only, not run), Madelung/Ewald audit, fresh direct confirmation. Sibling 74b10 (#55, also Claude-refitted) / 74b30 (#95, different lowq family) params used only as scale sanity, not as seed, since current 74b20 coefficients dominate. Searched README/BACKLOG/FAILED/OVERTAKEN/RESULTS/log/claims + library INDEX text (crowding-term, refit-frozen-entries, ewald-energy-madelung-2d-3d, packaged-motion-amplitude-layers); library/lib.py not run (cloned-code execution risk), INDEX text search replicated, pushes via GitHub API.

**Success:** fresh direct/paired gain >3 SE vs current #98 weights re-measured identically, compression/crowded-start/R-hat/export gates pass (.npz, no erf/asinh in export), then update PR #98 in place with Muse Spark 1.3 disclosure, CI check. **Inconclusive:** measured gain inside error bars/below gate, PR untouched. **Unresolved:** blocked before sampling. **Failed:** resolved negative only.

**If this retries something in FAILED.md or OVERTAKEN.md:** Claude log says this family is close to converged at 74b20 (rounds 3-4 flat) and a lower state needs new terms; further rounds are the test of that, with held-out selection. F-030/F-126 shell-strength copying avoided: all coefficients refit at target.
