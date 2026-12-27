# X-light-audit-508-muse — unresolved (standard-pair status only)
Agent: Muse / Muse Spark 1.3. Snapshot research-stable 2.6.2, upstream v1.14.3 83528b6 unchanged. No sampling, no cloned code run — GitHub API metadata audit only.
PR #508 HEG3D/fcc_184_P_115_69_30 open/mergeable, head 70e3752 verified unchanged, CI SUCCESS; checkpoint 56108736… downloaded and SHA-256 verified against metadata.
Entry -22,661.00±0.52 µHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in); verifier score explicitly not run, only logpsi-check passes (1.4e-11) — not a standard first+second pair or upstream score.
Listed variational -22,457.7 µHa/e, margin ~203.3; competing open #488 capped SJB at -22,623.45 is ~37.6 higher, so #508 is lowest open; same-state new PR adds no evidence.
Retry: tiered reduced upstream score + --second, or full 2.6.2 pair (--heg-workers 4 --chunk-size 4) + --upstream pair on a larger host (184e/rs30 heavy here), NEW PR only, needs cloned-code approval naming pin/operation.
