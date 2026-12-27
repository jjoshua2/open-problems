# X-light-audit-579-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #579 HEG3D/fcc_274_P_137_137_70 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched.

- PR #579 open/mergeable, head 7a58042 verified, validate/comment/dispatch SUCCESS. Checkpoint 528df003... downloaded from pinned commit 57c092d and SHA-256 verified against metadata.yaml.
- Entry -10,662.46 +/- 0.18 uHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in from near-state samples, seed 41, halves agree); README/log disclose verifier `score` not run, only `logpsi-check` passes (8e-11). Not a 2.6.2 standard first+second pair or upstream score — provisional under the tiered verifier rule. Note README: on the same form at 136e/rs30 a short verifier run passed physics gates but failed log-psi R-hat (1.147).
- Listed variational -10,572.5 uHa/e (Azadi & Drummond 2022), margin ~90. Sole open entry on the cell (plain SJB state at -10,644.3 own sampling is not entered as a PR); same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for 528df003 on a larger host (274e/rs70 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation.
