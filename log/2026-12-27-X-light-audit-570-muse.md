# X-light-audit-570-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #570 HEG3D/fcc_232_P_145_87_40 against research-stable 2.6.2 snapshot (upstream verifier v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched.

- PR #570 open/mergeable, head a9555df verified unchanged, validate/comment/dispatch SUCCESS. Checkpoint 8cd457f1... downloaded from pinned commit 57c092d and SHA-256 verified against metadata.yaml.
- Entry -17,625.84 +/- 0.47 uHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in from near-state samples, seed 41, halves -17,625.92/-17,625.76); README/log disclose verifier `score` not run, only `logpsi-check` passes (5.7e-11). Not a 2.6.2 standard first+second pair or upstream score — provisional under the tiered verifier rule. README notes on the same form at 136e/rs30 a short verifier run passed physics gates but failed log-psi R-hat (1.147).
- Listed variational -17,447.9 uHa/e (Azadi & Drummond 2022), margin ~177.9. Competing open #502 capped three-body SJB at -17,602.01 +/- 0.17 uHa/e is ~23.8 higher, so #570 is lowest open; same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for 8cd457f1 on a larger host (232e/rs40 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation.
