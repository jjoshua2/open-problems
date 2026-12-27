# X-light-audit-554-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #554 HEG3D/fcc_140_P_105_35_60 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream verifier v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched, no new PR.

- PR #554 open/mergeable, head 12bbf2d verified unchanged, CI validate/comment/dispatch SUCCESS. Checkpoint c5fe6473... downloaded from pinned commit 57c092d (raw.githubusercontent; github.com/raw returned a 503 page on first try) and SHA-256 verified against metadata.yaml.
- Entry -12,270.60 +/- 0.21 uHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in from near-state samples, seed 41, halves -12,270.81/-12,270.39); README/log disclose verifier `score` not run, only `logpsi-check` passes (2.7e-11). Not a 2.6.2 standard first+second pair or upstream score — provisional under the tiered verifier rule. README notes on the same form at 136e/rs30 a short verifier run passed physics gates but failed log-psi R-hat (1.147).
- Listed variational -12,206.3 uHa/e (Azadi & Drummond 2022), margin ~64.3; competing open #373 capped SJB at -12,249.31 is ~21.3 higher, so #554 is lowest open on the cell and a same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for c5fe6473 on a larger host (140e/rs60 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation.
