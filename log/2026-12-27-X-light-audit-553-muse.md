# X-light-audit-553-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #553 HEG3D/fcc_140_P_105_35_50 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream verifier v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched, no new PR.

- PR #553 open/mergeable, head 275d259 verified unchanged, CI validate/comment/dispatch SUCCESS. Checkpoint 2fa6ca7c... downloaded from pinned commit 57c092d and SHA-256 verified against metadata.yaml.
- Entry -14,457.64 +/- 0.29 uHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in from near-state samples, seed 41, halves -14,457.06/-14,458.22); README/log disclose verifier `score` not run, only `logpsi-check` passes (1.1e-10). Not a 2.6.2 standard first+second pair or upstream score — provisional under the tiered verifier rule. README notes on the same form at 136e/rs30 a short verifier run passed physics gates but failed log-psi R-hat (1.147).
- Listed variational -14,341.5 uHa/e (Azadi & Drummond 2022), margin ~116.1; competing open #372 capped SJB at -14,433.97 is ~23.7 higher, so #553 is lowest open on the cell and a same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for 2fa6ca7c on a larger host (140e/rs50 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation.
