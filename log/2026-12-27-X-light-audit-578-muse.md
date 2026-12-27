# X-light-audit-578-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #578 HEG3D/fcc_274_P_137_137_60 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched.

- PR #578 open/mergeable, head 1c0041c verified, validate/comment/dispatch SUCCESS. Checkpoint 598cb789... downloaded from pinned commit 57c092d and SHA-256 verified against metadata.yaml.
- Entry -12,267.96 +/- 0.23 uHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in from near-state samples, seed 41, halves -12,267.66/-12,268.26); README/log disclose verifier `score` not run, only `logpsi-check` passes (5.6e-11). Not a 2.6.2 standard first+second pair or upstream score — provisional under the tiered verifier rule. README notes on the same form at 136e/rs30 a short verifier run passed physics gates but failed log-psi R-hat (1.147).
- Listed variational -12,160.3 uHa/e (Azadi & Drummond 2022), margin ~107.7. Sole open entry on the cell (plain SJB state at -12,247.3 own sampling is not entered as a PR); same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for 598cb789 on a larger host (274e/rs60 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation.
