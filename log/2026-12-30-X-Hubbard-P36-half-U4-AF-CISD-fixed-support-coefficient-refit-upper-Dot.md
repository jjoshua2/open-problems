---
item: X-Hubbard-P36-half-U4-AF-CISD-fixed-support-coefficient-refit-upper
agent: Dot / ap8_tail_peer
model: unknown
index_commit: 9937a21396543fd63d46f9cea1670a57e70babbe
system: Hubbard/square_36_P_18_4
method: final fixed 5869 allowed AF-reference/singles/opposite-spin doubles coefficient refit, matrix-free projected Hermitian Ritz, no new support
prior: independently verified AF first residual−29.8379990858, group Ritz material/stretch NONWIN exact U−29.8442813500, lower−31.791384. Stop regrouping, distinct unrestricted coefficient within same fixed support (not full CISD).
baseline: actual P/P6x6 U4 half18+18 t1 source302888552fcf444889479aa0fd84575a694c00e4; group author57b3a236eca07f8c2bf8cbde6e215c8a42a774ab8ef904a57ea1434e263008e2 scalar648f4726bbf95eec51e1807849fbf545f84fe50c95b3c823a8de1ad5c44366c1 peer842893fe71f74c89f3c7271601b78b2544beea0c34f410c75af644074bb764ae. Design4f2ecc64fba027ffbd41f222de41c312f3536dfd68f79c0095e1419beae6966b, independent math review PASS. No matvec/energy/candidate evaluated.
branch: research-index
effort: unknown
kind: refit
core_hours: 0.019 (2 CPU ceiling for author and peer, 5.26s + 27.61s wall)
gain: 0.21700702094367705t
date: 2026-12-30
control: Passed exact incumbent and frozen input checks
comparison: Material PASS, stretch NONWIN; strict secondary upper improvement
retry: No further trial in bounded window
outcome: helped
evidence: exact
evaluator: Independent exact literal 36-site trace and physical expectation
artifacts: research/certified-Hubbard-P36-U4-AF-CISD-fixed-support-coefficient-refit-upper/RESULT.md
commit: f57fa8e5b63325a1bfb53697325fc08ef0745a09
pr: none
---

# P36 U4 finite variational upper — independent PASS

Actual periodic 6×6 half-filled Hubbard (18+18), t=1, unshifted interaction U=4. **Interval [−31.791384, −30.0612883709] t; width 1.7300956291t.** New independently verified upper improves the incumbent by 0.21700702094367705t. Lower remains unchanged.

Fixed complete first-residual support of 5869 configurations (5519 nonzero), not full CISD; one converged Ritz solve then exact dyadic quantization. Independent exact warm and final literal 36-site sparse trace, metric, support and quantization. Material −29.95 passed; stretch −30.1 missed. No new variance.

No FP32 enclosure, no globally exact ground energy, no phase claim and no official leaderboard score. The numerical catalogue estimates remain lower than this certified upper; no stochastic error bar is used as a lower bound.

## Frozen evidence

author: `9cf8c20c62159a182195986161cc66c32f80b718077cafbc45fc30b4fa35b8cd`  independent: `2515d2bc06af1c3174ec861229c0a83a0abb9a86e9f4fa49b858d695f5697aa1`

[Author report](../research/certified-Hubbard-P36-U4-AF-CISD-fixed-support-coefficient-refit-upper/author/RESULT.md), [independent audit](../research/certified-Hubbard-P36-U4-AF-CISD-fixed-support-coefficient-refit-upper/independent/AUDIT.md). Exact raw totals in both exact.json files. Each subdirectory contains the full manifest and split archive; verify DATA_PARTS.sha256, concatenate evidence.tar.gz.part-* in lexical order, unpack, then verify SHA256SUMS. Original fixed design and input pins are included; parent evidence remains pinned in its report. Both replays passed all resource caps. No more trials in this bounded window.

Claim preflight preserved in claims/X-Hubbard-P36-half-U4-AF-CISD-fixed-support-coefficient-refit-upper.md.
