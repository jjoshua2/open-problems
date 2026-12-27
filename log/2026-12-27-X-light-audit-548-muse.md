# X-light-audit-548-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #548 HEG3D/fcc_178_P_89_89_60 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream verifier v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched, no new PR.

- PR #548 open/mergeable, head 9ff17f6 verified unchanged, CI validate/comment/dispatch SUCCESS. Checkpoint be79b5d1... downloaded from pinned commit 57c092d and SHA-256 verified against metadata.yaml.
- Entry -12,271.61 +/- 0.20 uHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in from near-state samples, seed 41, halves -12,271.59/-12,271.64); README/log disclose verifier `score` not run, only `logpsi-check` passes (1e-10). Not a 2.6.2 standard first+second pair or upstream score — provisional under the tiered verifier rule. README notes on the same form at 136e/rs30 a short verifier run passed physics gates but failed log-psi R-hat (1.147).
- Listed variational -12,206.3 uHa/e (Azadi & Drummond 2022), margin ~65.3; competing open #360 capped SJB at -12,247.34 is ~24.3 higher, so #548 is lowest open on the cell and a same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for be79b5d1 on a larger host (178e/rs60 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation.
