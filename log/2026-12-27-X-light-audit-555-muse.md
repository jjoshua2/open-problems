# X-light-audit-555-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #555 HEG3D/fcc_140_P_105_35_70 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream verifier v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched.

- PR #555 open/mergeable, head 687b8a4 verified unchanged. Checkpoint e84de1fb... downloaded from pinned commit 57c092d and SHA-256 verified against metadata.yaml.
- Entry -10,667.30 +/- 0.17 uHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in from near-state samples, seed 41, halves -10,667.09/-10,667.52); README/log disclose verifier `score` not run, only `logpsi-check` passes (2.8e-11). Not a 2.6.2 standard first+second pair or upstream score — provisional under the tiered verifier rule. README notes on the same form at 136e/rs30 a short verifier run passed physics gates but failed log-psi R-hat (1.147).
- Listed variational -10,582.2 uHa/e (Azadi & Drummond 2022), margin ~85.1; competing open #374 capped SJB at -10,647.59 is ~19.7 higher, so #555 is lowest open on the cell and a same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for e84de1fb on a larger host (140e/rs70 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation.
