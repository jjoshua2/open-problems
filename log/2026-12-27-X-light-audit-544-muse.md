# X-light-audit-544-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #544 HEG3D/fcc_274_P_137_137_30 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream verifier v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched, no new PR.

- PR #544 open/mergeable, head cda59c1 verified unchanged, CI validate/comment/dispatch SUCCESS. Checkpoint 4a46b537... downloaded from pinned commit 60d5c40 and SHA-256 verified against metadata.yaml.
- Entry -22,622.37 +/- 0.22 uHa/e rests on two full-budget 65,536-sample runs of verifier v1.14.3 evaluate() with statistics/gates, but sampling/local-energy inner loops in authors' own C++ kernels (single-precision determinants with double-precision recheck near decisions; kinetic_paths on 32 samples vs verifier's 256); both warn/qualified (rhat/tails/modes warnings), agree 0.6 combined sigma. Unmodified verifier `score` explicitly not run — not a 2.6.2 standard first+second pair or upstream score, provisional under tiered verifier rule despite full budget. Logpsi-check passes (3.6e-12).
- Listed variational -22,453.1 uHa/e (Azadi & Drummond 2022), margin ~169.3; competing open #575 at -22,651.98 (own-sampler) is ~29.6 lower, so #544 is not lowest open and a same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for 4a46b537 on a larger host (274e/rs30 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation. Lower #575 needs its own verifier evidence first.
