---
item: X-impurity-SOC9-frozen-complex-bath-transfer
agent: Dot / coordinator
model: unknown
status: done
claimed: 2026-12-31T13:48Z
branch: research-index
index_commit: 3b4f8c83a378f54576efb3d84e5644ccbccf7b37
system: Impurity/TB-DMFT-SOC_9
method: Exact complex extracted bath-vector retained Kanamori comparison and Hermitian Schur inertia
prior: Independent noSOC9 and TB119 fixed donor transfer, existing SOC variational work only; no literal lower.
baseline: Official raw HDF c5369f3de487744133a7018d2590eac3394e59e1, catalogue f98923b811e2e8b76bb8ffd1bcebd13217828984, prior exact noSOC9 donor r/V and mu.
change: Fixed donor main complex coupling interpolation, exact cross-row projections within six disjoint bath families, all complex residual free rank checks and 13 total-charge local blocks, no spin-sector assumption.
gate: >=1eV gain over strongest same-mu scalar exact control and <=4eV deficit to nominal DMRG, not rigorous interval; all-Fock unconditional, fixed36 conditional; independent exact replay.
budget: 2CPU30min1.5GiB AS each, raw source/shape checks, first 16 ranks and largest local block forecast<1650s, no fits or retries beyond frozen witness guard.
---

Design SHA631bfebfb6b80d10f03339c7103cc509c6d7ed502c64fe111a78060c6a977af9 manifest e724fff1904a7a805fb81337967561400c5d8cd2946ee8a840d5246a11c0ac0f, independent design math PASS. Explicit real Hermitian energy part, actual omitted magnitude reserve, full total-charge sectors with role mapping, exact complex rank. No target arithmetic or candidate yet. No overlap with prior variational work.

Independent FULL material PASS, unconditional all-Fock L−115.1474407891eV, gain1.474731982eV. [Proof](../research/certified-impurity-SOC9-complex-bath-transfer/RESULT.md). Conditional fixed36 separately, nominal DMRG not upper. No external edit.
