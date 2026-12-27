# X-light-audit-550-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #550 HEG3D/fcc_178_P_89_89_80 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream verifier v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched, no new PR.

- PR #550 open/mergeable, head 7a63abb verified unchanged, CI validate/comment/dispatch SUCCESS. Checkpoint 13c6e0cc... downloaded from pinned commit 57c092d and SHA-256 verified against metadata.yaml.
- Entry -9,437.54 +/- 0.15 uHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in from near-state samples, seed 41, halves -9,437.58/-9,437.50); README/log disclose verifier `score` not run, only `logpsi-check` passes (6e-11). Not a 2.6.2 standard first+second pair or upstream score — provisional under the tiered verifier rule. README notes on the same form at 136e/rs30 a short verifier run passed physics gates but failed log-psi R-hat (1.147).
- Listed variational -9,382.2 uHa/e (Azadi & Drummond 2022), margin ~55.3; competing open #362 capped SJB at -9,419.48 is ~18.1 higher, so #550 is lowest open on the cell and a same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for 13c6e0cc on a larger host (178e/rs80 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation.
