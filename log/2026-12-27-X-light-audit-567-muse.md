# X-light-audit-567-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #567 HEG3D/fcc_226_P_113_113_70 against research-stable 2.6.2 snapshot (upstream verifier v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched.

- PR #567 open/mergeable, head e1e8671 verified unchanged, validate/comment/dispatch SUCCESS. Checkpoint acd9ca45... downloaded from pinned commit 57c092d and SHA-256 verified against metadata.yaml.
- Entry -10,666.03 +/- 0.17 uHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in from near-state samples, seed 41, halves -10,666.01/-10,666.04); README/log disclose verifier `score` not run, only `logpsi-check` passes (3.2e-11). Not a 2.6.2 standard first+second pair or upstream score — provisional under the tiered verifier rule. README notes on the same form at 136e/rs30 a short verifier run passed physics gates but failed log-psi R-hat (1.147).
- Listed variational -10,578.3 uHa/e (Azadi & Drummond 2022), margin ~87.7. Competing open #498 capped three-body SJB at -10,646.28 +/- 0.11 uHa/e is ~19.8 higher, so #567 is lowest open; same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for acd9ca45 on a larger host (226e/rs70 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation.
