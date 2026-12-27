# X-light-audit-569-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #569 HEG3D/fcc_232_P_145_87_30 against research-stable 2.6.2 snapshot (upstream verifier v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched.

- PR #569 open/mergeable, head 931dda2 verified unchanged, validate/comment/dispatch SUCCESS. Checkpoint 269c1c93... downloaded from pinned commit 57c092d and SHA-256 verified against metadata.yaml.
- Entry -22,642.17 +/- 0.60 uHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in from near-state samples, seed 41, halves -22,642.66/-22,641.69); README/log disclose verifier `score` not run, only `logpsi-check` passes (7.4e-11). Not a 2.6.2 standard first+second pair or upstream score — provisional under the tiered verifier rule. README notes on the same form at 136e/rs30 a short verifier run passed physics gates but failed log-psi R-hat (1.147).
- Listed variational -22,434.0 uHa/e (Azadi & Drummond 2022), margin ~208.2. Competing open #501 capped three-body SJB at -22,611.55 +/- 0.22 uHa/e is ~30.6 higher, so #569 is lowest open; same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for 269c1c93 on a larger host (232e/rs30 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation.
