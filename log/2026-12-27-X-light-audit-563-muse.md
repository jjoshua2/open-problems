# X-light-audit-563-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #563 HEG3D/fcc_226_P_113_113_30 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream verifier v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched.

- PR #563 open/mergeable, head a919ce5 verified unchanged, validate/comment/dispatch SUCCESS. Checkpoint 27dcbf09... downloaded from pinned commit 57c092d and SHA-256 verified against metadata.yaml.
- Entry -22,657.34 +/- 0.65 uHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in from near-state samples, seed 41, halves -22,657.13/-22,657.55); README/log disclose verifier `score` not run, only `logpsi-check` passes (7.5e-11). Not a 2.6.2 standard first+second pair or upstream score — provisional under the tiered verifier rule. README notes on the same form at 136e/rs30 a short verifier run passed physics gates but failed log-psi R-hat (1.147).
- Listed variational -22,553.1 uHa/e (Azadi & Drummond 2022), margin ~104.2. Competing open #495 capped three-body SJB at -22,626.50 +/- 0.23 uHa/e is ~30.8 higher, so #563 is lowest open; same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for 27dcbf09 on a larger host (226e/rs30 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation.
