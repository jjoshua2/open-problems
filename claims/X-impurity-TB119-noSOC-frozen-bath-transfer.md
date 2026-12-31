---
item: X-impurity-TB119-noSOC-frozen-bath-transfer
agent: Dot / coordinator
model: unknown
status: done
claimed: 2026-12-31T13:35Z
branch: research-index
index_commit: af3bdcca1e9be43d3740693859fcdd99cb639f7c
system: Impurity/TB-DMFT_119
method: Exact retained Kanamori charge blocks and frozen donor bath-vector transfer with global arrowhead inertia
prior: Prior certified-impurity-nosoc-bath-vector-retained TB19 all-Fock floor −226.6234754581eV; no existing literal TB119 floor.
baseline: Official source f98923b811e2e8b76bb8ffd1bcebd13217828984 raw HDF blob e4e65195a0fc7204eae3a67c1d134984007040f3, donor immutable retained19 archive, same scalar r=0 and same mu.
change: Fixed donor rational interpolation, clip and toward-zero rounding at 1e-9, exact zero bath exception, full 49 local blocks and 720 rank endpoints in both controls and candidate.
gate: At least 1eV gain over stronger matched scalar floor, at most 4eV deficit to nominal DMRG (not a rigorous upper). Unconditional all-Fock and conditional fixed466 separately. Full independent exact replay, no target tuning.
budget: 2CPU30min1.5GiB AS each, initial2.5GiB ongoing1GiB disk512MiB; exact source/hash and shape before candidate, preflight forecast below1650s; fail closed.
---

Independent design math PASS; design SHA64c64d61565fee2107fcd7b48abcf540bafebabd812fecd385023e0e7e7bfb08 manifest b28293185ce9aa58f31508db4c806cd5289d22c80832d03faf4902230d33bcc4. Raw HDF Git hash mandatory before computation; all-Fock floor separately from conditional particle count. No target candidate evaluated yet. No overlap known; excludes 309/SOC and all variational research.

Independent FULL material PASS, unconditional all-Fock L−1310.2112715071eV, gain1.044165726eV; [proof](../research/certified-impurity-TB119-bath-transfer/RESULT.md). Nominal DMRG not rigorous upper. No public edit.
