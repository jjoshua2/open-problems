---
item: X-impurity-TB119-noSOC-frozen-bath-transfer
agent: Dot / coordinator
model: unknown
index_commit: af3bdcca1e9be43d3740693859fcdd99cb639f7c
system: Impurity/TB-DMFT_119
method: Exact retained Kanamori charge blocks and frozen donor bath-vector transfer with global arrowhead inertia
prior: Prior certified-impurity-nosoc-bath-vector-retained TB19 all-Fock floor −226.6234754581eV; no existing literal TB119 floor.
baseline: Official source f98923b811e2e8b76bb8ffd1bcebd13217828984 raw HDF blob e4e65195a0fc7204eae3a67c1d134984007040f3, donor immutable retained19 archive, same scalar r=0 and same mu.
branch: research-index
effort: unknown
kind: check
core_hours: under .01 CPU-hours exact run ceiling, separate input transport
gain: first actual unconditional lower; 1.044165726eV material improvement over matched control
date: 2026-12-31
control: same mu scalar row/retained, same r row and retained, source hash, prior donor exact reproduction and independently all local and free rank certificates
comparison: fixed donor mapping, no fit or scan; nominal DMRG comparator not certified
retry: material PASS; separate prospective SOC transfer only with new source-specific model
outcome: helped
evidence: exact
evaluator: independent exact retained local interaction and global arrowhead inertia certificate
artifacts: research/certified-impurity-TB119-bath-transfer/RESULT.md
commit: immutable author and peer archives
pr: none
---

# TB-DMFT_119 no-SOC literal star fixed donor bath-vector transfer — independent FULL PASS
Actual Impurity/TB-DMFT_119 source HDF Git e4e65195a0fc7204eae3a67c1d134984007040f3 (3,180,392 bytes), official pin f98923b811e2e8b76bb8ffd1bcebd13217828984. Literal binary64 physical values, full 6×119 channels and 720 physical one-particle orbitals. Original real diagonal source and spin/orbital symmetry verified. Reuse independently certified donor TB19 exact r/V law with one fixed rational interpolation, clip and directed rounding, same frozen mu across scalar and transfer comparisons, exact epsilon=0 exception; no target tuning. Complete original local interaction with robust SF/PH absolute retained comparison and binary source reserve. All four comparisons 49 charge sectors each, 16384 positive rows/196 witnesses, both residual arrowhead spectra 2×720 sorted rank lower endpoints exact inertia. Prior donor TB19 lower independently reproduced; all238 transfer entries, authenticated bit receipts, every exact row/rank independently compare.
**Unconditional all-Fock lower −1310.2112715071 eV = −13102112715071/10000000000, first genuine lower for literal TB119.** Same number conditionally at fixed total N466, but actual published DOF semantics unresolved; use all-Fock result only in registry. Same strongest scalar r=0 floor −1311.2554372331; gain1.044165726eV exceeds fixed1eV; transferred row −1310.3353124741; retention gains0.124040967eV. Nominal best DMRG −1307.5645416735742, deficit2.6467298335258eV meets nominal gate≤4eV; NOT a rigorous upper/interval. No exact ground, phase, FP32 or accepted record.
Author FINAL cf0a88792f86abb3defec5a6cba49e0d6c4934c2a2c7c8915b21eab72c7e9564 / AUTHOR5c7a717c5029b106b49bfef51562d73df24e3084efefe8f64b9a0759497f7416, one run5.918 s/RSS90520KiB. Independent precompare e0497a6663827c418f5ffc1a98d2aaccad34316a79e598db1844d29e51007a98, final1fb7aa1464f5c13207f4ff83a8212a5f62f47d32c60457e55a8930be8efaac91, 7.927s/RSS107316KiB; independently enumerated all243/1443 HDF numeric datasets, all physically relevant binary values agree and extra13 confirm interaction/noSOC. Post-freeze compare type-only fix preserved, no candidate rerun. Actual reservation5766ce6c4492f17584f933b459cc66b76eab5726 audit39c5ab42894cbca3d87eaba168a675ac3e0e872a69a2659ee8d21de7137c8c0c. [Peer](peer/REVIEW.md), [restore](archives/RESTORE.md).
