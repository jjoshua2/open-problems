# X-light-audit-571-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #571 HEG3D/fcc_232_P_145_87_50 against research-stable 2.6.2 snapshot (upstream verifier v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched.

- PR #571 open/mergeable, head 85bd66a verified unchanged, validate/comment/dispatch SUCCESS. Checkpoint 9963a36b... downloaded from pinned commit 57c092d and SHA-256 verified against metadata.yaml.
- Entry -14,458.50 +/- 0.28 uHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in from near-state samples, seed 41, halves -14,458.84/-14,458.17); README/log disclose verifier `score` not run, only `logpsi-check` passes (5.2e-11). Not a 2.6.2 standard first+second pair or upstream score — provisional under the tiered verifier rule. README notes on the same form at 136e/rs30 a short verifier run passed physics gates but failed log-psi R-hat (1.147).
- Listed variational -14,338.7 uHa/e (Azadi & Drummond 2022), margin ~119.8. Competing open #503 capped three-body SJB at -14,434.77 +/- 0.14 uHa/e is ~23.7 higher, so #571 is lowest open; same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for 9963a36b on a larger host (232e/rs50 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation.
