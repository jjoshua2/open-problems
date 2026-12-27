# X-light-audit-580-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #580 HEG3D/fcc_274_P_137_137_80 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched.

- PR #580 open/mergeable, head 69be1f7 verified, validate/comment/dispatch SUCCESS. Checkpoint 3c6a7487... downloaded from pinned commit 57c092d and SHA-256 verified against metadata.yaml (first fetch hit a GitHub 503 HTML page; raw retry matched).
- Entry -9,435.17 +/- 0.16 uHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in from near-state samples, seed 41, halves agree); README/log disclose verifier `score` not run, only `logpsi-check` passes (6e-11). Not a 2.6.2 standard first+second pair or upstream score — provisional under the tiered verifier rule.
- Listed variational -9,343.1 uHa/e (Azadi & Drummond 2022), margin ~92.1. Competing open #507 plain capped SJB quotes -9,418.02 +/- 0.08 (accelerated evaluate() twice, unmodified score not run), ~17.2 higher, so #580 is lowest open on the cell; same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for 3c6a7487 on a larger host (274e/rs80 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation.
