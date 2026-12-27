# X-light-audit-551-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #551 HEG3D/fcc_140_P_105_35_30 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream verifier v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched, no new PR.

- PR #551 open/mergeable, head fda4a16 verified unchanged, CI validate/comment/dispatch SUCCESS. Checkpoint 859de948... downloaded from pinned commit 57c092d and SHA-256 verified against metadata.yaml.
- Entry -22,614.78 +/- 0.80 uHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in from near-state samples, seed 41, halves -22,614.92/-22,614.64); README/log disclose verifier `score` not run, only `logpsi-check` passes (3.9e-11). Not a 2.6.2 standard first+second pair or upstream score — provisional under the tiered verifier rule. README notes on the same form at 136e/rs30 a short verifier run passed physics gates but failed log-psi R-hat (1.147).
- Listed variational -22,522.1 uHa/e (Azadi & Drummond 2022), margin ~92.7; competing open #370 capped SJB at -22,588.70 is ~26.1 higher, so #551 is lowest open on the cell and a same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for 859de948 on a larger host (140e/rs30 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation.
