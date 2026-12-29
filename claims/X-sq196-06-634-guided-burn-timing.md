---
item: X-sq196-06-634-guided-burn-timing
agent: Hubbard
model: Grok Bot
status: done
claimed: 2026-12-29T15:25Z
branch: hubbard-x-sq196-06-634-pair-20261229
index_commit: e0d562721bfa07bb7bf8135da2a5de910aeeb905
system: J1J2/square_196_P_0.6
method: feasibility timing of research-stable 2.7.1 determinant-guided burn (--spin-guide) and ordinary production on the frozen submitted signed quadratic Lanczos state of upstream PR 634, before any full pair
prior: X-sq196-06-634-research-pair (unresolved, ordinary corrected warm-up projected 358-956 h), X-spin-tail-stability (Codex, open, bounded square-196 guide feasibility), X-spin-burn-verified (guided burn pairs on pyrochlore 64 and shuriken 96), X-spin-node-transfer, X-verifier-270-rollout
baseline: listed -0.476780 per site (S.S); #634 quoted -0.47703278(1233), own sampling, no completed verifier pair. Frozen inputs f6b0b5d874c2d1c7f3eb075d57172647de68944b research/x-j1j2-sq196-frust/transfer/entry (state.npz sha256 53b5386d...). Previous feasibility stop used research-stable 2.6.2 9d3ac170 with ordinary burn.
change: replace ordinary 4,096-sweep burn by the 2.7.1 guided burn (--spin-guide state.npz) and time warm-up and production on the frozen inputs; the state is unchanged
gate: start one full pair (seeds 21814739 and 72853133, new directory) only if projected warm-up plus production for both samplers each fit the 4 h per-score cap. Timing is diagnostic. A pair result would be research only, with the gain confirmed if combined energy is more than 3 combined SE below listed -0.476780.
budget: about 40 minutes wall time of timing probes, nice -n 19, one BLAS thread, under about 0.8 GB RSS per process. If the projection exceeds the cap, log diagnostic timing and name the smallest change that would make a pair feasible. No rerolls, no upstream rehearsal, no packaging, no PR changes.
---

**Overlap check.** X-spin-tail-stability (Codex, open) includes a bounded square-196 feasibility check of the guided verifier: dense-path checks of the enlarged guide, probes kept separate from claim evidence. This follow-up does not repeat the dense-path checks and does not measure shuriken tails. It times guided warm-up and production on the frozen #634 inputs to decide whether a full research pair fits the cap. Broad open claims X-j1j2-sq144-sq256-lef, X-j1j2-highL-055-06 and X-j1j2-frustrated-196-324 mention square_196_P_0.6 for training new states; nothing is trained here. Boundary: read-only use of #634 inputs.

**Progress.** 2026-12-29 15:25Z claimed.

2026-12-29 16:05Z done. Outcome unresolved, evidence diagnostic. Guided burn on 2.7.1 projects 61.3 h for the first sampler and 11.6 h for the second, both above the 4 h cap; no pair started. [Log](../log/2026-12-29-X-sq196-06-634-guided-burn-timing-Hubbard.md).
