# X-light-audit-565-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #565 HEG3D/fcc_226_P_113_113_50 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream verifier v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched.

- PR #565 open/mergeable, head a2d0c7e verified unchanged, validate/comment/dispatch SUCCESS. Checkpoint 6675a56a... downloaded from pinned commit 57c092d and SHA-256 verified against metadata.yaml.
- Entry -14,461.02 +/- 0.32 uHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in from near-state samples, seed 41, halves -14,461.59/-14,460.45); README/log disclose verifier `score` not run, only `logpsi-check` passes (2.1e-10). Not a 2.6.2 standard first+second pair or upstream score — provisional under the tiered verifier rule. README notes on the same form at 136e/rs30 a short verifier run passed physics gates but failed log-psi R-hat (1.147).
- Listed variational -14,340.3 uHa/e (Azadi & Drummond 2022), margin ~120.7. Competing open #494 capped three-body SJB at -14,438.01 +/- 0.14 uHa/e is ~23.0 higher, so #565 is lowest open; same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for 6675a56a on a larger host (226e/rs50 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation.
