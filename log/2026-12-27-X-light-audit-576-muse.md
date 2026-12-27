# X-light-audit-576-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #576 HEG3D/fcc_274_P_137_137_40 against research-stable 2.6.2 snapshot (upstream verifier v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched.

- PR #576 open/mergeable, head a9d0b4c verified, validate/comment/dispatch SUCCESS. Checkpoint 1c6a6a87... downloaded from pinned commit 57c092d and SHA-256 verified against metadata.yaml.
- Entry -17,630.07 +/- 0.46 uHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in from near-state samples, seed 41, halves -17,630.39/-17,629.74); README/log disclose verifier `score` not run, only `logpsi-check` passes (4.9e-11). Not a 2.6.2 standard first+second pair or upstream score — provisional under the tiered verifier rule. README notes on the same form at 136e/rs30 a short verifier run passed physics gates but failed log-psi R-hat (1.147).
- Listed variational -17,482.4 uHa/e (Azadi & Drummond 2022), margin ~147.7. Sole open entry on the cell (plain SJB state at -17,605.7 own sampling is not entered as a PR); same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for 1c6a6a87 on a larger host (274e/rs40 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation.
