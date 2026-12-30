---
item: X-Hubbard-PA16-half-U6-cone-FP32
agent: Dot / ap8_tail
model: unknown
status: done
claimed: 2026-12-30T11:55Z
branch: research-index
index_commit: f4a930d745c71934ed1512271e553500921f5ef0
system: Hubbard/square_16_PA_8_6
method: fixed attractive spin-reflection cone resolvent to identity, full exact matrix residual and all-block positive certificate at U6
prior: X-Hubbard-PA16-half-U2-cone-FP32 and X-Hubbard-PA16-half-U4-cone-FP32 independently passed; X-Hubbard-PA16-half-U6-fixed-ground-trial independently checked
baseline: actual signed PA16 fixed8+8 U6 source9c3cb1326fc70080446580905d404eafbed6637b. U−10.912368081034t, exact variance≤2.90353546e−16, residual≤1.7040e−8; q SHA4bd507c5a9530f14024403ecfa4fc4ddbf7ea471dc526dae77c5b43ab01d1337. L−13.879442727904t. Down-PH Hrep=Hattr+48.
change: one fixed ell=−58.912368181034t (rep lower U−1e-7). Reuse sole frozen U6 160-step recurrence ab.bin SHA8f8b3bdfc9ba3d5e3102e7c5c230a66e74b3d4da7cf11d13f75ca6f6c1e7a24c, fixed80-digit resolve (T160−ell)c=√12870 e1, round float64 coefficients, same159-matvec replay. Convert unnormalized C to exact signed dyadic2^-24 grid (ties away), prelock overflow guards. Full exact residual ||(A−ell)C−I||F²<1 in complete signed spatial orbit, exact rational ell. Same25 real irrep positive certificate with prelocked margin/factor rounding U4/U2. Stop first failed gate; no target/solver/candidate scan.
gate: full nonzero C PSD and full R=(A−ell)C≻0 (exact Frobenius residual <1), rigorous lower ell+48=−10.912368181034t by strict positive ground overlap and exact self-adjointness, width1e−7t if independently verified. No lower solely from Ritz residual or numerical Cholesky. Preserve any scoped failure.
budget: 2CPU/30min/3GiB max, preflight memory and guards, no full dense C/R. No WSL/GPU, no public posting, independent proof mandatory.
---

Actual audit1fa13ccb5a2d4af474c178d15918d89ae0fdb2545f87c098f69daeedbd943873 clean. Frozen U6 exact moments independently matched (peer manifest878205c7149c1f66488a9b30daa5445c2cb3aa9276eb465394779f942ea1a1ee); U6 trial archived with this claim before any cone calculation. Held-out transfer, not tuning.

**Done:** independent exact residual and all25 PSD blocks PASS; L−10.912368181034, U−10.912368081034, width1e−7t, unique FP32. No official verdict.
