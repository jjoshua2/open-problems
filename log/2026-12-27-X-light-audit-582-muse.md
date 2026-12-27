# X-light-audit-582-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #582 HEG3D/fcc_130_P_65_65_40 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched.

- PR #582 open/mergeable, head 325264d verified, validate/comment/dispatch SUCCESS. Checkpoint 96d45565... downloaded from pinned commit 57c092d and SHA-256 verified against metadata.yaml.
- Entry -17,657.62 +/- 0.48 uHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in from near-state samples, seed 41, halves agree); README/log disclose verifier `score` not run, only `logpsi-check` passes (6e-11). Not a 2.6.2 standard first+second pair or upstream score — provisional under the tiered verifier rule.
- Listed variational -17,576.6 uHa/e (Azadi & Drummond 2022), margin ~81. Competing open #256 plain capped SJB quotes -17,630.27 +/- 0.23 (accelerated evaluate() twice, unmodified score not run), ~27.3 higher, so #582 is lowest open on the cell; same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for 96d45565 on a larger host (130e/rs40 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation.
