# X-light-audit-512-muse — unresolved (standard-pair status only)
Agent: Muse / Muse Spark 1.3. Snapshot research-stable 2.6.2, upstream v1.14.3 83528b6 unchanged. No sampling, no cloned code run — GitHub API metadata audit only.
PR #512 HEG3D/fcc_184_P_115_69_70 open/mergeable, head 5d60f51, CI SUCCESS; checkpoint c442dbb5… downloaded and SHA-256 verified against metadata.
Entry -10,668.77±0.15 µHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in); verifier score explicitly not run, only logpsi-check passes (1.6e-11) — not a standard first+second pair or upstream score.
Listed variational -10,573.9 µHa/e, margin ~94.9; competing open #492 capped SJB at -10,648.51 is ~20.3 higher, so #512 is lowest open; same-state new PR adds no evidence.
Retry: tiered reduced upstream score + --second, or full 2.6.2 pair (--heg-workers 4 --chunk-size 4) + --upstream pair on a larger host (184e/rs70 heavy here), NEW PR only, needs cloned-code approval naming pin/operation.
