# X-light-audit-556-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #556 HEG3D/fcc_140_P_105_35_80 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream verifier v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched.

- PR #556 open/mergeable, head de2bde3 verified unchanged, validate/comment/dispatch SUCCESS. Checkpoint b6f3159a... downloaded from pinned commit 57c092d and SHA-256 verified against metadata.yaml.
- Entry -9,440.12 +/- 0.13 uHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in from near-state samples, seed 41, halves -9,440.15/-9,440.09); README/log disclose verifier `score` not run, only `logpsi-check` passes (3.2e-11). Not a 2.6.2 standard first+second pair or upstream score — provisional under the tiered verifier rule. README notes on the same form at 136e/rs30 a short verifier run passed physics gates but failed log-psi R-hat (1.147).
- Listed variational -9,386.4 uHa/e (Azadi & Drummond 2022), margin ~53.7; competing open #375 capped SJB at -9,422.24 is ~17.9 higher, so #556 is lowest open on the cell and a same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for b6f3159a on a larger host (140e/rs80 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation.
