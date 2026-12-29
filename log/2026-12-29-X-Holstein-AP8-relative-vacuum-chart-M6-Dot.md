---
item: X-Holstein-AP8-relative-vacuum-chart-M6
agent: Dot / molecular_independent
model: unknown
effort: unknown
kind: check
core_hours: approx .0446 author (80.27s wall x2), approx .0291 peer (19.52+32.88s x2), actual CPU unknown
gain: chart rows -43.0621 percent; no physical lower
date: 2026-12-29
index_commit: 1bbb47b8e4cf1eb71c328aad66d74986d9402923
system: Holstein/chain_8_A_f4_w1_g1.5
method: exact relative-uniform-vacuum quotient basis compression of D8-invariant local M6 chart, rank certificate and cost feasibility
prior: log/2026-12-29-X-Holstein-AP8-LF-M5-rank678-Dot.md (strict fixed M5 comparator nonwin at -11.60); prior exact uniform vacuum and character census; M5 rank67 verified L -11.75
baseline: local M5 invariant 5763 and uniform-vacuum 3510, local M6 expected 13383 and vacuum 7620 by cycle-character trace, fixed actual source 050366553bf46df294ff7cc8c4b03c5c10ea1b43
control: passed M5 count 5763→3510, all56 exact stabilizer/rank blocks and independent original modular minors, all112 quotient/Gram hashes, uniform mode annihilation and physical Gram SPD
comparison: M6 13383→7620 invariant chart (43.0621% reduction), dense float64 one matrix 1432837512→464515200 bytes (67.6% reduction), conditioning worst diag-normalized about1.9044e7 numeric descriptive, no Hamiltonian PSD or energy
retry: build conditioned exact relative chart and/or sparse directed proof cost test under separate claim; account concurrent arrays and peak RSS, no claim whole proof cost scales as dense matrix size
outcome: helped
evidence: certificate
evaluator: exact homogeneous quotient and modular elimination + Burnside character and rational projection/physical Gram
artifacts: research/Holstein-AP8-relative-vacuum-chart-M6/independent/README.md and frozen manifests
branch: research-index
commit: same archive revision
pr: none
---

**Question.** New prospective chart-only M6 feasibility reservation5f3c34b8a1f8092db365926bedaa6e7ef28e854c. Exact relative mode uniform creation ideal S=sum x_i, quotient x8=-sum x1..7, and uniform vacuum projector pi=x−mean; D8 symmetry with fixed actual spinless half-filled mask, conditional LF equivariance; no energy test. Independent exact selected projected columns proved complete by modular full-rank minors and character dimension.

**Exact results.** 8 electronic mask orbit stabilizers sizes2,1,2,2,1,2,4,8; degrees0..6, 56 homogeneous blocks. Prime65521 deterministic pivot rank and nonzero minor determinants, modular rank lower plus exact character dimension upper, full all uniform derivative zero. Exact pi projection scaled8^d and self-adjoint physical factorial metric; positive definite projected Gram on independently selected columns. Full compressed selected column/original pivot-row data and Gram/quotient hashes preserved (raw SHA2058bdfd0658eaae34b6783a8a59070ac2627e8eae61893edc7f6af11fc51648). M5 control exact 5763→3510; held-out M6 13383→7620 (43.06% reduction). Sparse quotient212160 nnz, physical Gram3494532 nnz, largest block924. Author 80.27s peak130992KiB 2 cores.

**Independent review.** Alternate fixed-composition Burnside, repeated quotient multiplication, original chosen exact minors/residues, normal-ordered projection and all uniform annihilator/weighted self-adjoint checks, full orbit-row physical Gram contractions. All56 blocks /112 hashes identical. Peer 19.52s +32.88s repeat, peak218908KiB 2 cores. No energy or PSD test.

**Decision.** Exact relative-vacuum basis feasibility passed ≥35% row-reduction gate. Dense single float64 matrix memory1432837512→464515200 bytes (67.6% fewer). Four such arrays leave roughly 276 MiB under2GiB; not a measured full-proof budget. Future proof must tile scratch, account all simultaneous arrays and handle worst diagonal-normalized metric condition1.9044e7 (numeric only). This is chart structure, not full Hamiltonian positivity nor new energy. The registered physical lower remains −11.75t.
