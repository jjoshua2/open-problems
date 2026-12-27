# X-light-audit-546-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #546 HEG3D/fcc_178_P_89_89_40 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream verifier v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched, no new PR.

- PR #546 open/mergeable, head 0b23e89 verified unchanged, CI validate/comment/dispatch SUCCESS. Checkpoint 70979d77... downloaded from pinned commit 57c092d and SHA-256 verified against metadata.yaml.
- Entry -17,630.37 +/- 0.44 uHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in from near-state samples, seed 41, halves -17,629.27/-17,631.46); README/log disclose verifier `score` not run, only `logpsi-check` passes (5e-11). Not a 2.6.2 standard first+second pair or upstream score — provisional under the tiered verifier rule. README notes on the same form at 136e/rs30 a short verifier run passed physics gates but failed log-psi R-hat (1.147).
- Listed variational -17,544.5 uHa/e (Azadi & Drummond 2022), margin ~85.9; competing open #479 capped SJB at -17,600.09 is ~30.3 higher, so #546 is lowest open on the cell and a same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for 70979d77 on a larger host (178e/rs40 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation.
