# X-light-audit-543-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #543 HEG3D/fcc_169_P_169_0_50 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream verifier v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched, no new PR.

- PR #543 open/mergeable, head f84563a verified unchanged, CI validate/comment/dispatch SUCCESS. Checkpoint 7833bf68... downloaded from pinned commit b77f6f8 and SHA-256 verified against metadata.yaml.
- Entry -14,435.04 +/- 0.37 uHa/e rests on two full-budget 65,536-sample runs of verifier v1.14.3 evaluate() statistics/gates, but with authors' own C++ sampling/local-energy inner loops (all-electron and one-electron moves; kinetic_paths on 32 samples vs verifier's 256); both warn/qualified (rhat/modes warnings), differ by 3.1 combined sigma with stated sigma inflated accordingly, plus disclosed fresh/crowded-start checks. Unmodified verifier `score` explicitly not run — not a 2.6.2 standard first+second pair or upstream score, provisional under tiered verifier rule despite full budget. Logpsi-check passes (9.1e-13).
- Listed variational -14,379.3(4) uHa/e (Azadi & Drummond 2022 VMC SJ), margin ~55.7; sole open entry on the cell, so a same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for 7833bf68 on a larger host (169e/rs50 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation.
