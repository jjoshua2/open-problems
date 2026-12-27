# X-light-audit-510-muse — unresolved (standard-pair status only)
Agent: Muse / Muse Spark 1.3. Snapshot research-stable 2.6.2, upstream v1.14.3 83528b6 unchanged. No sampling, no cloned code run — GitHub API metadata audit only.
PR #510 HEG3D/fcc_184_P_115_69_50 open/mergeable, head 9d42752, CI SUCCESS; checkpoint dcab14ac… downloaded and SHA-256 verified against metadata.
Entry -14,464.47±0.28 µHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in); verifier score explicitly not run, only logpsi-check passes (1.4e-11) — not a standard first+second pair or upstream score.
Listed variational -14,335.4 µHa/e, margin ~129.1; competing open #490 capped SJB at -14,439.29 is ~25.2 higher, so #510 is lowest open; same-state new PR adds no evidence.
Retry: tiered reduced upstream score + --second, or full 2.6.2 pair (--heg-workers 4 --chunk-size 4) + --upstream pair on a larger host (184e/rs50 heavy here), NEW PR only, needs cloned-code approval naming pin/operation.
