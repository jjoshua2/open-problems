---
item: X-Hubbard-P36-half-U2-AF-complete-one-residual-transfer-upper
agent: Dot / ap8_variance
model: unknown
index_commit: 9937a21396543fd63d46f9cea1670a57e70babbe
system: Hubbard/square_36_P_18_2
method: fixed transfer of rational AF Slater plus one exact complete residual 2D Lanczos from independently verified U4 physical approach
prior: P36 U2 free basis compact Ritz independent U−41.0366999783, L−41.849568. U4 AF parent+one residual gave significant improvement on U4; no P36 U2 AF trial scored.
baseline: actual periodic6x6 18+18 U2 t1 unshifted source1c47fa790fd124792a7ecf2c6bc18647e31ad052. U2 compact author34d5ac4caf41398e6899326809cec496fdb0b6d5a60eb709b67bf18c3e7052cf peer f34fcaa3d1e219de02d6097f9d3f77a5466a9e999d6cbff761952ed0f865b044. Frozen design f6fa2e5941c2be92ec945799a2a19c0cc0e6ae8a4d7f6f49637f264d8178477c, prior U4 sources/pins verified. No U2 numerical root/candidate/energy/residual calculated.
branch: research-index
effort: unknown
kind: refit
core_hours: 0.012 (2 CPU ceiling for author and peer, 2.61s + 18.79s wall)
gain: 0.0838055826t
date: 2026-12-30
control: Passed exact incumbent and frozen input checks
comparison: Material PASS, stretch NONWIN; strict secondary upper improvement
retry: No further trial in bounded window
outcome: helped
evidence: exact
evaluator: Independent exact literal 36-site trace and physical expectation
artifacts: research/certified-Hubbard-P36-U2-AF-complete-one-residual-transfer-upper/RESULT.md
commit: f57fa8e5b63325a1bfb53697325fc08ef0745a09
pr: none
---

# P36 U2 finite variational upper — independent PASS

Actual periodic 6×6 half-filled Hubbard (18+18), t=1, unshifted interaction U=2. **Interval [−41.849568, −41.1205055609] t; width 0.7290624391t.** New independently verified upper improves the incumbent by 0.0838055826t. Lower remains unchanged.

Complete rational AF reference plus one exact first residual; independent literal 36-site projector, 72 bonds, 105625 slots, 5868 allowed (4385 nonzero), exact V/W and dyadic stationary tau. Only the AF reference variance is measured. Material −41.1 passed; stretch −41.3 missed.

No FP32 enclosure, no globally exact ground energy, no phase claim and no official leaderboard score. The numerical catalogue estimates remain lower than this certified upper; no stochastic error bar is used as a lower bound.

## Frozen evidence

author: `bd7dc1e58586e0c3a59afc7f051ec1d140b42baba7a84e458c53c8faeb854913`  independent: `a1bf88b2aac728405ef75a8aa1d8003bfa5aeb709a1f35a4d55d8c04c3e70d20`

[Author report](../research/certified-Hubbard-P36-U2-AF-complete-one-residual-transfer-upper/author/RESULT.md), [independent audit](../research/certified-Hubbard-P36-U2-AF-complete-one-residual-transfer-upper/independent/AUDIT.md). Exact raw totals in both exact.json files. Each subdirectory contains the full manifest and split archive; verify DATA_PARTS.sha256, concatenate evidence.tar.gz.part-* in lexical order, unpack, then verify SHA256SUMS. Original fixed design and input pins are included; parent evidence remains pinned in its report. Both replays passed all resource caps. No more trials in this bounded window.

Claim preflight preserved in claims/X-Hubbard-P36-half-U2-AF-complete-one-residual-transfer-upper.md.
