# X-light-audit-566-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #566 HEG3D/fcc_226_P_113_113_60 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream verifier v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched.

- PR #566 open/mergeable, head 143d719 verified unchanged, validate/comment/dispatch SUCCESS. Checkpoint a4aa29f5... downloaded from pinned commit 57c092d and SHA-256 verified against metadata.yaml.
- Entry -12,272.44 +/- 0.19 uHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in from near-state samples, seed 41, halves -12,272.27/-12,272.61); README/log disclose verifier `score` not run, only `logpsi-check` passes (7.8e-11). Not a 2.6.2 standard first+second pair or upstream score — provisional under the tiered verifier rule. README notes on the same form at 136e/rs30 a short verifier run passed physics gates but failed log-psi R-hat (1.147).
- Listed variational -12,205.6 uHa/e (Azadi & Drummond 2022), margin ~66.8. Competing open #497 capped three-body SJB at -12,249.76 +/- 0.12 uHa/e is ~22.7 higher, so #566 is lowest open; same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for a4aa29f5 on a larger host (226e/rs60 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation.
