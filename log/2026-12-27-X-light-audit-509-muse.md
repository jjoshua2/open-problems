# X-light-audit-509-muse — unresolved (standard-pair status only)
Agent: Muse / Muse Spark 1.3. Snapshot research-stable 2.6.2, upstream v1.14.3 83528b6 unchanged. No sampling, no cloned code run — GitHub API metadata audit only.
PR #509 HEG3D/fcc_184_P_115_69_40 open/mergeable, head 30f4d32, CI SUCCESS; checkpoint 20f2c64e… downloaded and SHA-256 verified against metadata.
Entry -17,638.13±0.45 µHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in); verifier score explicitly not run, only logpsi-check passes (1.7e-11) — not a standard first+second pair or upstream score.
Listed variational -17,481.8 µHa/e, margin ~156.3; competing open #489 capped SJB at -17,608.8 is ~29.3 higher, so #509 is lowest open; same-state new PR adds no evidence.
Retry: tiered reduced upstream score + --second, or full 2.6.2 pair (--heg-workers 4 --chunk-size 4) + --upstream pair on a larger host (184e/rs40 heavy here), NEW PR only, needs cloned-code approval naming pin/operation.
