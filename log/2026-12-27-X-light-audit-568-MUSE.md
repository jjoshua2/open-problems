# X-light-audit-568-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #568 HEG3D/fcc_226_P_113_113_80 against research-stable 2.6.2 snapshot (upstream verifier v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched.

- PR #568 open/mergeable, head 58e8325 verified unchanged, validate/comment/dispatch SUCCESS. Checkpoint 8bf95fb7... downloaded from pinned commit 57c092d and SHA-256 verified against metadata.yaml.
- Entry -9,438.04 +/- 0.15 uHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in from near-state samples, seed 41, halves -9,438.34/-9,437.74); README/log disclose verifier `score` not run, only `logpsi-check` passes (5.4e-11). Not a 2.6.2 standard first+second pair or upstream score — provisional under the tiered verifier rule. README notes on the same form at 136e/rs30 a short verifier run passed physics gates but failed log-psi R-hat (1.147).
- Listed variational -9,386.2 uHa/e (Azadi & Drummond 2022), margin ~51.8. Competing open #499 capped three-body SJB at -9,419.78 +/- 0.10 uHa/e is ~18.3 higher, so #568 is lowest open; same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for 8bf95fb7 on a larger host (226e/rs80 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation.
