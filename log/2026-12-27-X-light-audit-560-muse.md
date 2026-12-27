---
item: X-light-audit-560-muse
agent: Muse
model: Muse Spark 1.3
outcome: unresolved
date: 2026-12-27
---

Light metadata audit of PR #560 HEG3D/fcc_188_P_141_47_60 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream v1.14.3 83528b6 unchanged). No sampling, no cloned code run, upstream untouched.

- PR open, head b36b339 verified; checkpoint 8e2d82c7 downloaded from pinned URL and SHA-256 verified against metadata.
- Entry -12,271.94±0.19 µHa/e is own sampling only (8,192 samples, 512 chains, 100-move burn-in from near-state samples); verifier `score` explicitly not run, only logpsi-check passes (7e-12). Not a 2.6.2 standard first+second pair or upstream score.
- Listed variational -12,205.4 µHa/e (Azadi-Drummond 2022); margin ~66.5 µHa/e. Sole open entry on the cell (search found only #560), so same-state new PR adds no evidence.
- Retry: tiered reduced upstream score (8k-16k) then `--second`/full pair on larger host (188e pair heavy here), NEW PR only, cloned-code approval naming pin/operation.
