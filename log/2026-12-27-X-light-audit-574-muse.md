# X-light-audit-574-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #574 HEG3D/fcc_232_P_145_87_80 against research-stable 2.6.2 snapshot (upstream verifier v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched.

- PR #574 open/mergeable, head c2bec6b verified, validate/comment/dispatch SUCCESS. Checkpoint f770c8b5... downloaded from pinned commit 57c092d and SHA-256 verified against metadata.yaml.
- Entry -9,437.44 +/- 0.13 uHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in from near-state samples, seed 41, halves -9,437.53/-9,437.36); README/log disclose verifier `score` not run, only `logpsi-check` passes (5.8e-11). Not a 2.6.2 standard first+second pair or upstream score — provisional under the tiered verifier rule. README notes on the same form at 136e/rs30 a short verifier run passed physics gates but failed log-psi R-hat (1.147).
- Listed variational -9,348.2 uHa/e (Azadi & Drummond 2022), margin ~89.2. Competing open #506 capped three-body SJB at -9,418.95 +/- 0.09 uHa/e is ~18.5 higher, so #574 is lowest open; same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for f770c8b5 on a larger host (232e/rs80 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation.
