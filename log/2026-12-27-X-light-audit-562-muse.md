# X-light-audit-562-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #562 HEG3D/fcc_188_P_141_47_80 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream verifier v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched.

- PR #562 open/mergeable, head eaacfc0 verified unchanged, validate/comment/dispatch SUCCESS. Checkpoint 302cb0cc... downloaded from pinned commit 57c092d and SHA-256 verified against metadata.yaml.
- Entry -9,439.01 +/- 0.14 uHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in from near-state samples, seed 41, halves -9,439.12/-9,438.89); README/log disclose verifier `score` not run, only `logpsi-check` passes (9.5e-12). Not a 2.6.2 standard first+second pair or upstream score — provisional under the tiered verifier rule. README notes on the same form at 136e/rs30 a short verifier run passed physics gates but failed log-psi R-hat (1.147).
- Listed variational -9,382.9 uHa/e (Azadi & Drummond 2022), margin ~56.1. Sole open entry on the cell (plain SJB at -9,422.5 own sampling not entered), so a same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for 302cb0cc on a larger host (188e/rs80 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation.
