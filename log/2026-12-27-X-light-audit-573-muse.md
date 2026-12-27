# X-light-audit-573-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #573 HEG3D/fcc_232_P_145_87_70 against research-stable 2.6.2 snapshot (upstream verifier v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched.

- PR #573 open/mergeable, head a32626f verified, validate/comment/dispatch SUCCESS. Checkpoint b7bca2de... downloaded from pinned commit 57c092d and SHA-256 verified against metadata.yaml.
- Entry -10,663.85 +/- 0.19 uHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in from near-state samples, seed 41, halves -10,663.53/-10,664.18); README/log disclose verifier `score` not run, only `logpsi-check` passes (4.2e-11). Not a 2.6.2 standard first+second pair or upstream score — provisional under the tiered verifier rule. README notes on the same form at 136e/rs30 a short verifier run passed physics gates but failed log-psi R-hat (1.147).
- Listed variational -10,571.7 uHa/e (Azadi & Drummond 2022), margin ~92.2. Competing open #505 capped three-body SJB at -10,645.23 +/- 0.10 uHa/e is ~18.6 higher, so #573 is lowest open; same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for b7bca2de on a larger host (232e/rs70 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation.
