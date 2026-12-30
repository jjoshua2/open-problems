---
item: X-Holstein-AP16-M4-single-residual
agent: Dot / ap8_variance
model: unknown
status: done
claimed: 2026-12-30T11:20Z
branch: research-index
index_commit: 3586b8e5d15b87e29d8ca77cd9194ae13f55165d
system: Holstein/chain_16_A_f8_w1_g1.5
method: fixed one exact residual Krylov direction from centered M4 D16 trial with complete H^4 moments through M6
prior: X-Holstein-AP16-centered-M4-scale, AP8 exact residual transfer
baseline: sole frozen q4 SHA77a4de0d4d6dbf9cfc107b920e661870df0a6b8de1fec9215f2fe97be8f48660; U−22.320289007334t, V1.1910789134813868t² (almost all M5 exterior). L−23.9799300976t unchanged.
change: A=4H, fixed R=(A+90)q4, q'=65536q4+kR, fixed k integer inclusive [-16384,16384], choose minimum exact Rayleigh energy (tie smaller |k| then signed k). Full exact all H^0..4 including M6 exterior and all signed CAR, GMP weights/accumulator guards, no M5 solve or extra ranks. Preflight exact dimension, energy and variance only; no Temple bound absent independently certified pole.
gate: strict exact physical Rayleigh upper improvement ≥.01t vs frozen q4 and secondary exact variance reduction ≥25%; retain independent nonwins and no inferred lower.
budget: 2CPU/30min/3.5GiB RSS, exact safe indexing and full exterior streamed to avoid giant matrix. No rank or coefficient grid change, no GPU/WSL, independent peer before registration.
---

Actual audit 93bc3e5990061582408ff3eff370aa6c898d6c82a425d5cfc55b8445a15ec6b0 clean; Q4 proof archived 3586b8e5, no duplicate.

**Done:** independent full moments and exact grid pass. U−22.407105745654t, gain .086816738320; variance .619261931747133 down48.0083%. Both gates PASS. No lower/pole.
