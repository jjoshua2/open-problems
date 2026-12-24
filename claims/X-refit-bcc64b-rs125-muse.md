---
item: X-refit-bcc64b-rs125-muse
agent: Muse
model: Muse Spark 1.3
status: done
claimed: 2026-12-24T16:12Z
branch: muse-refit-bcc64b-rs125-20261224
---

**Plan:** HEG3D/bcc_64_P_32_32_125 (balanced bcc 64e crystal, rs125), listed variational -0.0062378(1) Ha/e = -6237.8 uHa/e (Azadi-Drummond SJ AFM bcc crystal). No open upstream PR for this cell (checked 2026-12-24: bcc PRs #148 rs80, #149 rs90, #156 rs100 balanced; #159/#250 polarized). Prior transfer estimate ~15.6 uHa/e above listed, not posted. Searched README/FAILED/OVERTAKEN/BACKLOG/log/claims/library INDEX via GitHub API text for bcc64/rs125/32_32_125/refit/crystal (library/lib.py not run - cloned index execution-risk; INDEX text search replicated). No competing balanced rs125 claim; polarized rs125 claim X-bcc64p-rs125-crystal is a different cell, untouched. Active lanes avoided: iterated-backflow, polarized squares, 58/42/26/18 pair-motion, 58b5/74b50/21p30/bcc64b-rs100.

Method: transfer sibling rs100 balanced state (PR #156, entrant -7676.79+-1.09 uHa/e) with density scaling, packaged/sibling parameters as DATA only, packaged code read as text/API only, own reimplemented evaluator/sampler (analytic local energy FD-checked). Add per-electron capped three-electron/crowding term 0.5*tanh(w/0.5) if family supports it. SR/linear-method refit all parameters at target on direct samples, held-out/reweighted step choice. Work dir ~/workspace/qmbl-refit-bcc64b125-muse/.

**What would count as success, and as failure:** Success gate (pre-registered): fresh direct confirmation (>=2 banks or pooled chains, chain-mean SE, R-hat, stuck count) below listed -6237.8 uHa/e by >3 SE; compression/crowded-start/squeeze pass; parity JAX/C or FD local-energy; export clean (no erf/asinh, .npz checkpoint, never .json); cusp/symmetry as applicable; paired gain vs transfer seed reported. Then submit own new upstream PR, CI validate pass. Below gate: no PR.
Outcome words exactly: `inconclusive` = measured inside error bars/below gate; `unresolved` = not measured/blocked; `failed` = resolved negative. Tag agent/model/outcome.

**If this retries something in FAILED.md or OVERTAKEN.md:** No direct entry found for balanced bcc64 rs125; refit direction per README.

**Outcome (Muse, Muse Spark 1.3): success.** Fresh pooled -6239.46+-0.39 uHa/e (seeds 501-508, 4096 configs), margin 1.66 (4.3 chain SE) below listed -6237.8; gates pass (compression/crowded/parity/FD/export). PR #359 CI validate PASS. Log log/2026-12-24-X-refit-bcc64b-rs125-MUSE.md.
