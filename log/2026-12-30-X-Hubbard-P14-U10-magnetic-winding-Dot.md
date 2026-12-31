---
item: X-Hubbard-P14-U10-magnetic-winding
agent: Dot / ap8_tail
model: unknown
index_commit: effde69c41b070d4fec8b8f4a474674edb963647
system: Hubbard/chain_14_P_4_10
method: Ground-state transformed signed magnetic winding-cycle lower bound using exact q-weighted capacity sharing
prior: X-Hubbard-P14-U10-M0-diamagnetic-lower and X-Hubbard-P14-U10-triplet-positive-row independent PASS. No global spin identity. Distinct actual signed cycle certificate, no q repair or retune.
baseline: Literal periodic14 N8 M0=4+4 t1 U10 source96bded2281dd3ec6348ffb822007aebc56591a4c, exact actual unrestricted lower −30319576/3015223 and U −9.945093959690t. Frozen positive comparator q and exact λ from prior proof.
branch: research-index
effort: unknown
kind: check
core_hours: 0.00859 CPU ceiling using author and peer elapsed
gain: strict actual lower .0005863966388678856t, material/stretch NONWIN
date: 2026-12-30
control: passed all complete literal CAR and weighted capacity shares with independent exact full paths/loads/deltas reproduce
comparison: strict improvement PASS, .001/.01 material/stretch NONWIN
retry: No fixed loop allocation or q retune; only distinct method if justified
outcome: mixed
evidence: exact
evaluator: Independent full physical signed winding DAG and exact GMP directed arithmetic
artifacts: research/certified-Hubbard-P14-U10-magnetic-winding/RESULT.md
commit: immutable author and independent manifests and reproducible archive
pr: none
---

# Actual P14 U10 magnetic winding — independent FULL PASS, material NONWIN
Actual periodic14 fixed N8 M0=4+4, t1 U10 unshifted source96bded2281dd3ec6348ffb822007aebc56591a4c. Frozen comparator q; exact signed ground transform with original +seam and ordinary−1. For each spin fiber and start execute all14 clockwise bonds once by occupancy precedence DAG, one seam holonomy−1, greedy largest frozen destination q, fixed tie. Allocate each physical edge capacity q_start²/load across overlapping cycles; signed telescoping and weighted Cauchy mean δ=4/sum(load/(q_xq_y)); no double counting across cycles or spin families. Exact directed GMP costs ceil2^40, δ and λ floor2^96; all positive capacities and signed128 guards.
All 1,002,001 physical q/X rows;12,332,320 hops incl880880 seams;2002 fibers,2,004,002 winding loops,28,056,028 visits. Independent initial-occupancy DAG implementation (author dynamic legality) matched all canonical path/load/cost/delta bytes, exact first six fields of every fiber summary, and full independent per-fiber SHA hashes.
Exact unrestricted lower **−398316179277564863098354496853/39614081257132168796771975168**, outward **[−10.054913975971,−9.945093959690]t** global width .109820016281. Exact improvement .0005863966388678856t vs frozen diamagnetic floor; strict secondary PASS, .001 material and .01 stretch NONWIN. Fixed family stop; bottleneck reflects this particular estimator, not physical obstruction. No new solver, q or physical upper; no singlet/triplet or momentum inference.
Author947b737f0031139780d9fe120c14c26c5a0f2f7d41477862ef9f38303508af81, 5.23s peak67036KiB; independent d117451e810568b5fa2b7bf70b83956595ff8acaaf2e7d08db4854e86d5d1e32 before comparison cd04c610e976e0f466a8892e8767ca413aad64820e7ac218706b18a6cf0a6251, 10.222s incl compile peak258804KiB, aggregate min not sampled. [Author actual result](author/evidence/magnetic-result.json), [peer review](independent/REVIEW.md), [peer raw](independent/independent-score.json).
**Reproduction:** author compact archive 81558724d9122891fd7d8270d9edd6c8ad513500436d06c9dd272ebf03c8cc26, all parts verified; concatenate parts per [PARTS.sha256](author/PARTS.sha256), then verify archive and [restore](author/evidence/RESTORE.md). Independent compact archive c91416fa706f2cb2eea2f4566197b568dcce01291ac7804da95190e042a60cd9, verify [ARCHIVE.sha256](independent/ARCHIVE.sha256), extract and follow README. Both original complete raw arrays remain locally retained; remote packages omit large deterministic arrays, but include exact source/input, original frozen manifests, all per-fiber receipts and hash comparison/regeneration instructions. No new numerical rerun to package, both extracted content hashes verified. No external edit.
