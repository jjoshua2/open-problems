# X-light-audit-575-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #575 HEG3D/fcc_274_P_137_137_30 against research-stable 2.6.2 snapshot (upstream verifier v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched.

- PR #575 open/mergeable, head 7395c2a verified, validate/comment/dispatch SUCCESS. Checkpoint 17e9ed92... downloaded from pinned commit 57c092d and SHA-256 verified against metadata.yaml.
- Entry -22,651.98 +/- 0.60 uHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in from near-state samples, seed 41, halves -22,651.35/-22,652.60); README/log disclose verifier `score` not run, only `logpsi-check` passes (7.1e-11). Not a 2.6.2 standard first+second pair or upstream score — provisional under the tiered verifier rule. README notes on the same form at 136e/rs30 a short verifier run passed physics gates but failed log-psi R-hat (1.147).
- Listed variational -22,453.1 uHa/e (Azadi & Drummond 2022), margin ~198.9. Competing open #544 plain capped SJB at -22,622.37 +/- 0.22 uHa/e is ~29.6 higher, so #575 is lowest open; same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for 17e9ed92 on a larger host (274e/rs30 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation.
