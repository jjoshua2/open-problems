# X-light-audit-511-muse — unresolved (standard-pair status only)
Agent: Muse / Muse Spark 1.3. Snapshot research-stable 2.6.2, upstream v1.14.3 83528b6 unchanged. No sampling, no cloned code run — GitHub API metadata audit only.
PR #511 HEG3D/fcc_184_P_115_69_60 open/mergeable, head 628e32b, CI SUCCESS; checkpoint 72364d2d… downloaded and SHA-256 verified against metadata.
Entry -12,273.69±0.20 µHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in); verifier score explicitly not run, only logpsi-check passes (1.5e-11) — not a standard first+second pair or upstream score.
Listed variational -12,166.3 µHa/e, margin ~107.4; competing open #491 capped SJB at -12,251.52 is ~22.2 higher, so #511 is lowest open; same-state new PR adds no evidence.
Retry: tiered reduced upstream score + --second, or full 2.6.2 pair (--heg-workers 4 --chunk-size 4) + --upstream pair on a larger host (184e/rs60 heavy here), NEW PR only, needs cloned-code approval naming pin/operation.
