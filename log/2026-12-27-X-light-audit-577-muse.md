# X-light-audit-577-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #577 HEG3D/fcc_274_P_137_137_50 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched.

- PR #577 open/mergeable, head ae1d0ca verified unchanged, validate/comment/dispatch SUCCESS. Checkpoint 0d87ab9d... downloaded from pinned commit 57c092d and SHA-256 verified against metadata.yaml.
- Entry -14,457.01 +/- 0.33 uHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in from near-state samples, seed 41, halves -14,457.33/-14,456.68); README/log disclose verifier `score` not run, only `logpsi-check` passes (1.0e-10). Not a 2.6.2 standard first+second pair or upstream score — provisional under the tiered verifier rule. README notes on the same form at 136e/rs30 a short verifier run passed physics gates but failed log-psi R-hat (1.147).
- Listed variational -14,334.8 uHa/e (Azadi & Drummond 2022), margin ~122.2. Sole open entry on the cell (plain SJB state at -14,435.4 own sampling is not entered as a PR); same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for 0d87ab9d on a larger host (274e/rs50 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation.
