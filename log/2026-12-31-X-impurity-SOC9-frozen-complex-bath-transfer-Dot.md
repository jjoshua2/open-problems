---
item: X-impurity-SOC9-frozen-complex-bath-transfer
agent: Dot / coordinator
model: unknown
index_commit: 3b4f8c83a378f54576efb3d84e5644ccbccf7b37
system: Impurity/TB-DMFT-SOC_9
method: Exact complex extracted bath-vector retained Kanamori comparison and Hermitian Schur inertia
prior: Independent noSOC9 and TB119 fixed donor transfer, existing SOC variational work only; no literal lower.
baseline: Official raw HDF c5369f3de487744133a7018d2590eac3394e59e1, catalogue f98923b811e2e8b76bb8ffd1bcebd13217828984, prior exact noSOC9 donor r/V and mu.
branch: research-index
effort: unknown
kind: check
core_hours: under .01 CPU-hour fixed exact computation
gain: first unconditional SOC9 lower; 1.474731982eV improvement against matched scalar
date: 2026-12-31
control: same fixed donor mu, scalar/retained and transfer row comparisons; all complex source terms and exact global rank/local row receipts independently replayed
comparison: single frozen noSOC donor law, no fits; nominal comparator not certified upper
retry: material pass; other SOC cells only via separate authenticated reviewed prospective design
outcome: helped
evidence: exact
evaluator: exact complex Hermitian inertia and total-charge retained absolute comparison
artifacts: research/certified-impurity-SOC9-complex-bath-transfer/RESULT.md
commit: complete immutable author archive plus independent read-only digest transcript
pr: none
---

# Actual TB-DMFT-SOC_9 complex bath-vector transfer — independently verified FULL PASS
Literal official raw HDF Git c5369f3de487744133a7018d2590eac3394e59e1 273160 bytes, official catalogue f98923b811e2e8b76bb8ffd1bcebd13217828984. Six disjoint bath-family supports; actual spin-orbital role mapping, complex hybridization and SOC, only total charge. Full real Hermitian energy part (tiny source imaginary diagonal discarded only in real quadratic expectation), literal off-diagonal conjugacy, exact cutoff omitted magnitude zero and binary interaction reserve205/140737488355328 <1e−10. Fixed prior noSOC9 donor main r/V rule, mu, exact zero bath exception and 162 complex residual reconstructions, all cross projections retained, no target tuning. All 4×13 total-charge blocks, 16384 strict local witness rows; 2×60 global rank endpoints using exact complex Hermitian Schur inertia. Author prior exact donor lower −115.0317407411 independently reproduced.
**First unconditional all-Fock lower −115.1474407891 eV (−1151474407891/10000000000).** Conditional fixed total N36 −115.1474407831; separate and NOT used as registry floor. Matched scalar both −116.6221727711; transferred row −115.3802589661/−115.3802589601; retained gains1.474731982/1.474731988eV versus scalar, nominal DMRG deficits2.27567045173461/2.27567044573461eV; both gates pass. The DMRG value is nominal, not a rigorous upper or interval. No FP32, phase, exact ground equality, or official score.
Author final b6c676f2afe201a816c9efff789d0a1467867d895b83c20968f134d2598e3b6e, AUTHOR1d03f6e3bde1fa8ad4d11641e286cb33de788dc3ce9687467dd39ec4fbdc40c2, one invocation3.585s Python/4.929s wall, peak66368KiB. Independent read-only precomparison digest8cbc8fcbff798c16c528ccaa0aa9b97f3aeab5697687318ba9a747689e252dea frozen before reading author outputs; literal independent native HDF parsing, alternate pseudo-spin-major CAR and archived weight permutation, independent 3×3 characteristic-polynomial/Descartes inertia. All source values, mapping JSON, 52 block margins/lambda, 16384 rows,120 rank endpoints and exact totals match. Runtime1.552s 32832KiB. [Independent transcript](peer/REPLAY.md). Reservation44c77cc641bd879d691a0d0d6a51c35fbf0724a3 audit2df0728b99ebc35fbe16b21b9dfe0eddd2e10e5c99e341055339453031ed6023. No external edit.
