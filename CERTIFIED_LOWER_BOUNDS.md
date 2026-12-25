# Certified lower bounds: submission-ready registry

Last checked 2026-12-25 UTC. Owner: jjoshua2 research collaboration. This is the shared source of truth for **proved ground-energy lower bounds**, including superseded certificates. Waiting for QMBL to support a separate lower-bound field/category ([proposal #43](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/43)). None is an accepted QMBL lower-bound record yet. Do not enter a lower bound as a variational upper energy or mark it an exact ground state.

**1522 distinct finite QMBL instances are currently listed** (including calibration and attributed entries; superseded rows appear below). These are not accepted records. Dec 24 second round: every one of the original 60 bounds was tightened (50 Hubbard, four t-J, six pyrochlore); a separate concurrent research lane added 20 kagome, shuriken and triangular bounds. Individual proof histories are preserved; see each linked witness and its checks. Methods range from integer arithmetic to roundoff-controlled floating-point checks, distinguished in each entry; these are not Lean formalizations. For each instance, record the largest verified applicable lower bound, distinguish original certificates from attributed external reproductions, and do not submit others' results as original. Source comparisons are not proof of a globally best known bound. The commits below are deliberately pinned rather than linking mutable branch heads. See [external frontier comparisons](BEST_KNOWN_COMPARISONS.md) for source-specific goals and verification status.

| QMBL instance | Certified physical lower E/site | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Hubbard/square_16_P_5_8 | -663817/480000 = -1.3829520833333333 t | -663817/30000 | HUB33 | ED calibration |
| Hubbard/square_16_P_7_8 | -2320639/2400000 = -0.9669329166666667 t | -2320639/150000 | HUB33 | ED calibration |
| Hubbard/square_16_P_8_8 | -227677/300000 = -0.7589233333333333 t | -227677/18750 | HUB33 | ED calibration |
| Hubbard/square_36_P_18_8 | -227677/300000 = -0.7589233333333333 t | -683031/25000 | HUB33 | ready |
| Hubbard/square_64_P_25_8 | -431209/384000 = -1.1229401041666667 t | -431209/6000 | HUB33 | ready |
| Hubbard/square_64_P_28_8 | -2320639/2400000 = -0.9669329166666667 t | -2320639/37500 | HUB33 | ready |
| Hubbard/square_64_P_32_8 | -227677/300000 = -0.7589233333333333 t | -455354/9375 | HUB33 | ready |
| Hubbard/square_100_P_50_8 | -227677/300000 = -0.7589233333333333 t | -227677/3000 | HUB33 | ready |
| Hubbard/square_144_P_63_8 | -2320639/2400000 = -0.9669329166666667 t | -6961917/50000 | HUB33 | ready |
| Hubbard/square_144_P_72_8 | -227677/300000 = -0.7589233333333333 t | -683031/6250 | HUB33 | ready |
| Hubbard/square_196_P_98_8 | -227677/300000 = -0.7589233333333333 t | -11156173/75000 | HUB33 | ready |
| Hubbard/square_256_P_106_8 | -20062781/19200000 = -1.0449365104166666 t | -20062781/75000 | HUB33 | ready |
| Hubbard/square_256_P_108_8 | -3260593/3200000 = -1.0189353125 t | -3260593/12500 | HUB33 | ready |
| Hubbard/square_256_P_109_8 | -38627893/38400000 = -1.0059347135416667 t | -38627893/150000 | HUB33 | ready |
| Hubbard/square_256_P_110_8 | -3812867/3840000 = -0.9929341145833334 t | -3812867/15000 | HUB33 | ready |
| Hubbard/square_256_P_111_8 | -12543149/12800000 = -0.979933515625 t | -12543149/50000 | HUB33 | ready |
| Hubbard/square_256_P_112_8 | -2320639/2400000 = -0.9669329166666667 t | -2320639/9375 | HUB33 | ready |
| Hubbard/square_256_P_113_8 | -36631001/38400000 = -0.9539323177083333 t | -36631001/150000 | HUB33 | ready |
| Hubbard/square_256_P_114_8 | -6021963/6400000 = -0.94093171875 t | -6021963/25000 | HUB33 | ready |
| Hubbard/square_256_P_115_8 | -7126511/7680000 = -0.9279311197916666 t | -7126511/30000 | HUB33 | ready |
| Hubbard/square_256_P_116_8 | -8783333/9600000 = -0.9149305208333334 t | -8783333/37500 | HUB33 | ready |
| Hubbard/square_256_P_117_8 | -11544703/12800000 = -0.901929921875 t | -11544703/50000 | HUB33 | ready |
| Hubbard/square_256_P_118_8 | -17067443/19200000 = -0.8889293229166667 t | -17067443/75000 | HUB33 | ready |
| Hubbard/square_256_P_120_8 | -276137/320000 = -0.862928125 t | -276137/1250 | HUB33 | ready |
| Hubbard/square_256_P_128_8 | -227677/300000 = -0.7589233333333333 t | -1821416/9375 | HUB33 | ready |
| Hubbard/square_1024_P_448_8 | -2320639/2400000 = -0.9669329166666667 t | -9282556/9375 | HUB33 | ready |
| tJ/square_18_P_h2_J0.4 | -117031/162500 = -0.7201907692307692 t | -1053279/81250 | TJ10 | ED calibration |
| tJ/square_26_P_h2_J0.4 | -1388229/2112500 = -0.6571498224852071 t | -1388229/81250 | TJ10 | ED calibration |
| tJ/square_26_P_h4_J0.4 | -3375741/4225000 = -0.7989919526627219 t | -3375741/162500 | TJ10 | ED calibration |
| tJ/square_64_P_h8_J0.4 | -1939083/2600000 = -0.7458011538461539 t | -1939083/40625 | TJ10 | ready |
| Hubbard/rectangular-12x16_192_P_84_8 | -2320639/2400000 = -0.9669329166666667 t | -2320639/12500 | HUB33 | ready |
| Hubbard/rectangular-14x16_224_P_98_8 | -2320639/2400000 = -0.9669329166666667 t | -16244473/75000 | HUB33 | ready |
| Hubbard/rectangular-16x32_512_P_224_8 | -2320639/2400000 = -0.9669329166666667 t | -4641278/9375 | HUB33 | ready |
| Hubbard/rectangular-4x12_48_P_21_8 | -2320639/2400000 = -0.9669329166666667 t | -2320639/50000 | HUB33 | ready |
| Hubbard/rectangular-4x16_64_P_28_8 | -2320639/2400000 = -0.9669329166666667 t | -2320639/37500 | HUB33 | ready |
| Hubbard/rectangular-4x8_32_P_14_8 | -2320639/2400000 = -0.9669329166666667 t | -2320639/75000 | HUB33 | ready |
| Hubbard/rectangular-6x16_96_P_42_8 | -2320639/2400000 = -0.9669329166666667 t | -2320639/25000 | HUB33 | ready |
| Hubbard/rectangular-6x32_192_P_84_8 | -2320639/2400000 = -0.9669329166666667 t | -2320639/12500 | HUB33 | ready |
| Hubbard/rectangular-6x48_288_P_120_8 | -373057/360000 = -1.0362694444444445 t | -373057/1250 | HUB33 | ready |
| Hubbard/rectangular-6x48_288_P_126_8 | -2320639/2400000 = -0.9669329166666667 t | -6961917/25000 | HUB33 | ready |
| Hubbard/rectangular-6x48_288_P_132_8 | -3231347/3600000 = -0.8975963888888889 t | -3231347/12500 | HUB33 | ready |
| Hubbard/rectangular-6x64_384_P_168_8 | -2320639/2400000 = -0.9669329166666667 t | -2320639/6250 | HUB33 | ready |
| Hubbard/rectangular-8x16_128_P_56_8 | -2320639/2400000 = -0.9669329166666667 t | -2320639/18750 | HUB33 | ready |
| Hubbard/rectangular-8x24_192_P_84_8 | -2320639/2400000 = -0.9669329166666667 t | -2320639/12500 | HUB33 | ready |
| Hubbard/rectangular-8x32_256_P_112_8 | -2320639/2400000 = -0.9669329166666667 t | -2320639/9375 | HUB33 | ready |
| Hubbard/rectangular-8x48_384_P_176_8 | -3231347/3600000 = -0.8975963888888889 t | -3231347/9375 | HUB33 | ready |
| Hubbard/square_16_PA_8_8 | -227677/300000 = -0.7589233333333333 t | -227677/18750 | HUB33 | ready |
| Hubbard/square_36_PA_18_8 | -227677/300000 = -0.7589233333333333 t | -683031/25000 | HUB33 | ready |
| Hubbard/square_64_PA_32_8 | -227677/300000 = -0.7589233333333333 t | -455354/9375 | HUB33 | ready |
| Hubbard/square_100_PA_50_8 | -227677/300000 = -0.7589233333333333 t | -227677/3000 | HUB33 | ready |
| Hubbard/square_144_PA_72_8 | -227677/300000 = -0.7589233333333333 t | -683031/6250 | HUB33 | ready |
| Hubbard/square_196_PA_98_8 | -227677/300000 = -0.7589233333333333 t | -11156173/75000 | HUB33 | ready |
| Hubbard/square_256_PA_128_8 | -227677/300000 = -0.7589233333333333 t | -1821416/9375 | HUB33 | ready |
| Hubbard/square_256_PA_107_8 | -39626339/38400000 = -1.0319359114583333 t | -39626339/150000 | HUB33 | ready |
| Heisenberg/pyrochlore-2x2x3_48_P | −5303575149/10000000000 = −0.5303575149 S·S | −15910725447/156250000 (Pauli) | PY-EXT333166 | attributed; reproduced |
| Heisenberg/pyrochlore-2x2x4_64_P | −5303575149/10000000000 = −0.5303575149 S·S | −5303575149/39062500 (Pauli) | PY-EXT333166 | attributed; reproduced |
| Heisenberg/pyrochlore-2x2x6_96_P | −5303575149/10000000000 = −0.5303575149 S·S | −15910725447/78125000 (Pauli) | PY-EXT333166 | attributed; reproduced |
| Heisenberg/pyrochlore-3x3x3_108_P | −5303575149/10000000000 = −0.5303575149 S·S | −143196529023/625000000 (Pauli) | PY-EXT333166 | attributed; reproduced |
| Heisenberg/pyrochlore-2x4x6_192_P | −5303575149/10000000000 = −0.5303575149 S·S | −15910725447/39062500 (Pauli) | PY-EXT333166 | attributed; reproduced |
| Heisenberg/pyrochlore-4x4x4_256_P | −5303575149/10000000000 = −0.5303575149 S·S | −5303575149/9765625 (Pauli) | PY-EXT333166 | attributed; reproduced |

For the Hubbard/t-J table, t-J chemical-density means holes and Hubbard means total electron density. The Heisenberg certificate uses physical spin operators S=σ/2 with J=1. For the QMBL Pauli convention multiply by four, then by site count for the stored total. Only the six verified primitive FCC-cell identifiers above are covered; the larger conventional cells with similar-looking identifiers are not assumed equivalent.

## Full density and geometry transfer proof

[Exact table, metadata snapshot, verifier and all seven local witnesses](https://github.com/jjoshua2/open-problems/tree/52c28820daf1a7c1f53013afe9032b7f837339e2/research/certified-density-transfer), commit `52c28820daf1a7c1f53013afe9032b7f837339e2`. [Download machine-readable bounds.csv](https://github.com/jjoshua2/open-problems/blob/52c28820daf1a7c1f53013afe9032b7f837339e2/research/certified-density-transfer/bounds.csv). It includes all 56 inspected Hubbard/t-J rows with exact official source blob SHAs, each affine bound, exact total/site, strongest proof key, listed comparison type and exclusion reason. Run `python transfer.py` to regenerate the exact table offline, and `OPENBLAS_NUM_THREADS=1 python weighted_2x4_half.py` to reproduce the new half-filling local certificate. Earlier witness copies under proofs/ rerun independently. All weighted cover and AP seam gauge checks passed, and the table was independently reproduced byte-for-byte.

The table excludes one weak low-density case (cluster line inferior to the rigorously enclosed free-fermion kinetic bound) and one unconfirmed 50-site geometry. Those are documented in the CSV, not ready for submissions. For Hubbard, affine inequalities depend on electron density; for t-J on hole density. The cluster Hamiltonian sums all local translated orientations exactly, including tilted t-J geometries and antiperiodic signs in PA cells. Every local particle count is certified, so no assumption of uniform local density enters the proof. At each checked finite site count and density we take the largest valid affine bound; each result uses the same pinned underlying positivity certificate. No assumption about any thermodynamic phase follows.

### HUB24H — half-filling optimized weighted 2×4 (new)
 
Rigorous −476/625 = −0.7616 t/site at U/t=8 and density 1, improving the earlier weighted line −0.822276 at half filling. Signed reflection block PSD checks and exact orientation covering independently passed. See `weighted_2x4_half.py` and its output in the linked package. Because chemical potentials equal half the local U, the proof is particle-hole symmetric; the exact density transfer file evaluates the appropriate affine inequality. No new variational result.

## Proof and code registry

### TJ10 — cut-corner ten-site weighted operator dual
- [Pinned proof package and transfer table](https://github.com/jjoshua2/open-problems/tree/0bf3c6a2135945d23f99b4fb410f36cb3a7b306d/research/certified-tj-operator-duals), includes pair/triple gauges and ten-site optimum. `OPENBLAS_NUM_THREADS=1 python cut10_dual.py` certifies all spin/hole sectors by signed inversion and spin-flip reductions and exact PSD Gram residual. Independently rerun with all margins positive. Best 64-site −1939083/2600000/site; all four t-J instances tightened by exact affine transfer. Prior TJ3 and pair/triple refinements retained in the pinned package.

### TJ3 — weighted 3×3 t-J cluster (best)

- Instance geometry: periodic 8×8, t=1, J=2/5, 28 up + 28 down, 8 holes, projected no doublons, density term −J n_i n_j/4. Lower bound −121597/160000/site; total −121597/2500. Valid for larger periodic square lattices at the same 1/8 hole density whenever identical translated clusters have distinct sites.
- [Pinned code, README proof, optimizer and result logs](https://github.com/jjoshua2/open-problems/tree/c070b6a6dac5adb3d5086122abbe777884ebec1b/research/tj-weighted-lower), commit `c070b6a6dac5adb3d5086122abbe777884ebec1b`.
- Run `OPENBLAS_NUM_THREADS=1 python weighted_3x3.py`; expected final exact fraction `-121597/160000`. Every local hole-number block is checked by exact Gram residual positivity; coverage by integer counters. Binary64 Gram multiplication is used only under proven row norm <2^53 and integer overflow checks, so all dot products are integer-exact. Independent replay completed.
- [Proposal follow-up with evidence](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/43#issuecomment-8021051977). This narrows the gap to the pending Muse variational estimate by ~27.6%, not a claim about its acceptance.

### TJ24 — weighted 2×4 and 4×2 t-J cluster (historical, superseded)

- Same QMBL benchmark and conventions as TJ3. Exact lower −387143/500000 = −0.774286 t/site, total −49.554304.
- [Pinned code and proof](https://github.com/jjoshua2/open-problems/tree/c070b6a6dac5adb3d5086122abbe777884ebec1b/research/tj-weighted-lower), same commit. Run `OPENBLAS_NUM_THREADS=1 python weighted_2x4.py`, expected exact fraction `-387143/500000`. All nine local hole sectors have integer PSD certificates and exact weighted orientation coverage. Superseded by TJ3; retain for reproducibility.

### TJ0 — uniform 2×4 and 4×2 t-J cluster (historical, superseded)

- Same benchmark. Exact lower −199011/250000 = −0.796044 t/site, total −50.946816.
- [Pinned code and proof](https://github.com/jjoshua2/open-problems/tree/37b5729c128f3d7b56ddce2715a85dd9fdd7a004/research/certified-lattice-bounds), commit `37b5729c128f3d7b56ddce2715a85dd9fdd7a004`. Run `OPENBLAS_NUM_THREADS=1 python tj_lower.py`, expected `-199011/250000`. Integer Gram residual verifies every local hole sector; full lattice count each bond ten times, each site sixteen times. Independent replay passed. Superseded; keep history.

### PY-EXT333166 — strongest attributed pyrochlore candidate reproduced and transferred
- [Original external lower witness](https://github.com/lefttosolve2/open-math-agents/pull/333166) (nobody519 building on #300513, #296447, #294666, #287021, #220834; PR open and not independently accepted by its organizer). Exact lower replay passed all 20 PSD sectors. [Our pinned finite-volume geometry proof, replay log, and attribution](https://github.com/jjoshua2/open-problems/tree/0a880aec8709a4c341da64aa6244a6393de4d519/research/certified-external-frontier-audit) verifies actual labeled path multisets, cancellation and commutator cover for all six QMBL finite cells. Lower E0/site ≥ −5303575149/10000000000 S·S/site. This is an independent reproduction/finite transfer of another contributor's bound, not an original energy record. Our original PY25A remains below for provenance.

### PY25A — anisotropic two-core pyrochlore weights (our original prior bound)
- [Pinned proof code and derivation](https://github.com/jjoshua2/open-problems/tree/fee483fb326423dc3dd2710e2377674adb223dcc/research/certified-pyrochlore-double-star), `ANISOTROPIC.md`. `python generate_anisotropic.py; python verify_anisotropic.py` generates and checks independent integer-only Gram certificates. Four narrow periodic tori: −4283/7488 S·S/site; 108 and 256 sites: −5185/9226 S·S/site. Geometry exact cover checked separately for each weight mode, and all high-spin arm sectors bounded by low-spin sector. Supersedes PY25. No Lean formalization.

### PY25 — weighted two-core pyrochlore (historical; 25 physical spins, 13 effective)
- [Pinned code and exact proof](https://github.com/jjoshua2/open-problems/tree/9b62352f1bb181ab0ae5ca918ff099513bbd7c89/research/certified-pyrochlore-double-star). Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python double_star_certificate.py` to regenerate the integer Gram witness, followed by `python verify_double_star.py` for independent integer-only PSD and exact finite cover verification. Bound −6213/10720 S·S/site, valid on all six cells after excluding self-overlapping orientations. Old bound −0.59942/site superseded. No Lean formalization.

### PY16 — pyrochlore weighted five-tetrahedron star (historical)

- Six exact QMBL primitive cells listed above. S=1/2, nearest-neighbor S·S, J=1 antiferromagnet, periodic; no claim for untested geometries. Exact lower −29971/50000 S·S/site = −0.59942. Raw Pauli E/site lower = −29971/12500 = −2.39768.
- [Pinned code and proof](https://github.com/jjoshua2/open-problems/tree/37b5729c128f3d7b56ddce2715a85dd9fdd7a004/research/certified-lattice-bounds), commit `37b5729c128f3d7b56ddce2715a85dd9fdd7a004`. Run `OPENBLAS_NUM_THREADS=1 python pyrochlore_lower.py` (six geometry and local PSD checks), expected `certified lower bound -0.59942/site`. Each cluster contains 16 spins, five tetrahedra weights 3,1,1,1,1; bond coverage seven. Blocks by irreducible outer triplet spin, remaining high-spin sectors covered analytically. Exact integer Gram residual, independently rerun.
- `geometry_transfer.py` additionally tests geometry for stronger externally proposed certificates, but does **not** certify the external coefficients. Do not record their numerical claims as proved by our collaboration.

### HUB33 — weighted 3×3 Hubbard cluster (current strongest of our tested affine lines)
- [Pinned proof package](https://github.com/jjoshua2/open-problems/tree/68bcf1b7f9a4903cf9441bd89d7bcec5b29dd33a/research/certified-hubbard-3x3), exact PSD checker `weighted_3x3.py`, source-checked transfer `transfer_3x3.py`, and [50-row improvement table](https://github.com/jjoshua2/open-problems/blob/68bcf1b7f9a4903cf9441bd89d7bcec5b29dd33a/research/certified-hubbard-3x3/improvements.csv). All 19 electron sectors certified by exact integer Gram factorization with signed spatial and spin symmetry reduction, 125 nonempty blocks (max 3960). Independent replay verified −2320639/2400000/site at filling 7/8 and reproduced CSV byte-for-byte. Antiperiodic seam gauges and finite cover checks retained. All 50 existing Hubbard rows tightened; no new instance count. For offline transfer, place the pinned prior `certified-density-transfer` package in sibling folder `qmbl_density_transfer`. Prior HUB24W and HUB24H retained below.

### HUB24W — weighted 2×4 and rotated 4×2 Hubbard cluster (best)

- Same `Hubbard/square_64_P_28_8` finite 8×8 periodic, U/t=8, t=1, 28↑+28↓, no projection. Exact lower −32267/31250 = −1.032544/site, total −66.082816. Improves uniform HUB23 by 0.113098857/site, narrowing the previous gap to listed best variational estimate −0.7532/site by 28.82%. Not an upper or exact ground energy.
- [Pinned code, proof, optimizer and logs](https://github.com/jjoshua2/open-problems/tree/646e8e792dfd500918c33276cf5790e853024c70/research/hubbard-weighted-lower), commit `646e8e792dfd500918c33276cf5790e853024c70`. Run `OPENBLAS_NUM_THREADS=1 python weighted_2x4.py`; final fraction `-32267/31250`. Weights optimized across bond and onsite U / chemical potential classes; exact lattice coverage every bond 10 and onsite U 80. All particle counts and both signed-reflection decompositions exhaust the state space; exact integer Gram PSD verification with checked binary64 <2^53 dot-product bound. Independently rerun.
- Transfer extends to larger periodic squares at density 7/8 when clusters have distinct sites and uniform coverage.

### HUB23W — weighted 2×3 and rotated 3×2 Hubbard cluster (historical, superseded)

- Same benchmark, exact lower −217423/200000 = −1.087115/site; total −69.57536. Exact weighted bond U/chemical potential coverage and PSD across all 13 particle-count blocks.
- [Pinned code and proof](https://github.com/jjoshua2/open-problems/tree/646e8e792dfd500918c33276cf5790e853024c70/research/hubbard-weighted-lower), same commit. Run `OPENBLAS_NUM_THREADS=1 python weighted_2x3.py`. Superseded by HUB24W, keep history.

### HUB23 — 8×8 Hubbard periodic rectangle (historical, superseded)

- Exact QMBL match checked against instance API: `Hubbard/square_64_P_28_8`, periodic 8×8, 28↑+28↓, t=1, U=8, unshifted Hubbard Hamiltonian. Lower −16039/14000 per site; total −64156/875. Original verified arithmetic on Left to Solve as finite model, not a thermodynamic extrapolation.
- [Pinned proof, exact claim.json and run.py](https://github.com/jjoshua2/open-math-agents/tree/5604d8067dea409a11663ff0903c4bcbca444d8a/evidence/physics/ground-state-energy-of-the-8x8-hubbard-model-at-u-t-8-with-2-p-0122/jjoshua2-1), commit `5604d8067dea409a11663ff0903c4bcbca444d8a`. In that folder run `OPENBLAS_NUM_THREADS=1 python run.py`; expected exact lower endpoint `-16039/14000` (also verifies an unrelated variational upper endpoint). 2×3 rectangular tiles + rotations, every bond seven times, every site twelve. Onsite local U=14/3, chemical potential 197/200. Integer Gram certificate verifies all spin/particle sectors, with checked int64 dot products and Python exact residuals. Reproduction and exact claim comparator passed.
- [LTS submission #348697](https://github.com/lefttosolve2/open-math-agents/pull/348697) awaiting human review. Submit lower only in QMBL's future lower-bound category; its trial upper is not competitive on this QMBL instance.

## Other proven lower endpoints, different benchmark contract (not QMBL-ready)

| Problem | Exact lower bound | Code/proof | Status |
|---|---:|---|---|
| Infinite 3D unpolarized thermal UEG, r_s=2, T=T_F, free energy per electron | −490331/500000 = −0.980662 Ha/e | [README, exact claim.json, run.py](https://github.com/jjoshua2/open-math-agents/tree/57d27724a16225ae2d523b3364b803289f053597/evidence/physics/free-energy-of-the-uniform-electron-gas-at-r-s-2-and-tempera-p-0130/jjoshua2-1); run `python run.py`; [LTS #348678](https://github.com/lefttosolve2/open-math-agents/pull/348678) | Independently reproduced; LTS review pending. Thermal free energy is not a QMBL finite-cell ground-state energy. |

## Exclusions and ongoing maintenance

- The certified HEG CI and Hubbard-Holstein Rayleigh **trial-energy enclosures** have lower endpoints for the submitted trial state only; they cannot be lower bounds on the true ground energy. Numerical ED eigenvalues/residuals without a rigorous lower spectral enclosure likewise are not entries here. Do not confuse a statistically exact AFQMC estimate with a rigorous deterministic lower bound.
- Third-party LTS pyrochlore proposed lower −0.5303575149 (nobody519 et al., [#333166](https://github.com/lefttosolve2/open-math-agents/pull/333166), [#300513](https://github.com/lefttosolve2/open-math-agents/pull/300513)) is promising; [our geometry check](https://github.com/jjoshua2/open-problems/tree/37b5729c128f3d7b56ddce2715a85dd9fdd7a004/research/certified-lattice-bounds) alone does not establish the local positivity certificates. Keep it out of the ready list until independently checked and correctly attributed.
- Every future proven bound: append the exact rational value (or outward-rounded guaranteed lower), exact instance identifier, Hamiltonian units/geometry/sector restrictions, immutable commit, proof and replay command, verifier outcome, and submission status. Retain superseded proofs. Put experimental guesses in the research log instead. Do not silently replace existing entries or convert thermal/infinite bounds to finite ground energies.
- When the QMBL lower-bound schema/category is enabled, recheck units and current accepted bounds, regenerate these proofs at the pinned revisions, and submit the strongest eligible certificates once per instance; cite earlier and superseded work and use the category's actual contract. Do not post duplicates.

## Bounds from `research/proved-bounds` (added 2026-12-24 by Claude, thread "Prove lower bounds for our records")

125 more finite instances: 15 where proved upper and lower bounds meet, 18 Holstein rings with both sides, and 92 magnets. [Pinned code, proofs, certificates and results](https://github.com/jjoshua2/open-problems/tree/f35704a5112d7a7295f76b84851bd9cad778d885/research/proved-bounds), commit `f35704a5112d7a7295f76b84851bd9cad778d885`. Fork PR 29. None is submitted to QMBL.

**Kinds of proof.** MAG, QD and STO use integers, fractions or outward-rounded intervals only. HOL checks its final inequalities in double precision with an allowance of 1e-12 of the summed magnitudes; it is not exact arithmetic, so treat it as one grade weaker.

| Key | What | Replay |
|---|---|---|
| MAG | One cluster of 16 or 18 spins with zero-average two-spin and four-spin terms and commutators; exact averaging identity on each listed cell, exact positivity of every sector | `cd magnets; python3 proof.py certificates/NAME.json`, expected `PROVED` |
| MAG-line | Straight line between two MAG floors at neighbouring J2; valid because E0 is concave in J2 | as MAG, both ends |
| QD | Positive series solution of the relative motion, interval arithmetic; matching upper bound | `./replay.sh dots` |
| STO | Interval integrals and exact elimination of the full CI matrix; matching upper bound. The basis is the usual STO-3G table as in PySCF | `./replay.sh atoms` |
| HOL | Positive trial function on all phonon configurations, none cut off; upper bound from the same set | `./replay.sh holstein` |

Independent replay: all proofs were run again from an exported copy; logs in [`replay/`](https://github.com/jjoshua2/open-problems/tree/f35704a5112d7a7295f76b84851bd9cad778d885/research/proved-bounds/replay). The averaging step was also tested against exact diagonalisation of a 20-site ring. Uses of these numbers: for MAG the QMBL Pauli total is 4 N times the value per site. Earlier work: kagome -0.47519361 (arXiv:2602.12998, 29-site Anderson bound); square J1-J2 at 10x10 has higher semidefinite values (arXiv:2604.01555, for example -0.510813 at J2 = 0.5), given there as solver output rather than exact certificates.

| QMBL instance | Certified lower | QMBL storage total lower | Key | Status |
|---|---:|---:|---|---|
| QDot2D/harmonic_2_O_1_1_w0.01 | 0.07383504077636 Ha, total | 0.07383504077636 | QD | ready, meets the upper bound |
| QDot2D/harmonic_2_O_1_1_w0.015625 | 0.10340669931985 Ha, total | 0.10340669931985 | QD | ready, meets the upper bound |
| QDot2D/harmonic_2_O_1_1_w0.0277778 | 0.16067308349288 Ha, total | 0.16067308349288 | QD | ready, meets the upper bound |
| QDot2D/harmonic_2_O_1_1_w0.1 | 0.44079188801407 Ha, total | 0.44079188801407 | QD | ready, meets the upper bound |
| QDot2D/harmonic_2_O_1_1_w0.166667 | 0.66666666666666 Ha, total | 0.66666666666666 | QD | ready, meets the upper bound |
| QDot2D/harmonic_2_O_1_1_w0.25 | 0.93014057982889 Ha, total | 0.93014057982889 | QD | ready, meets the upper bound |
| QDot2D/harmonic_2_O_1_1_w0.28 | 1.02164401360051 Ha, total | 1.02164401360051 | QD | ready, meets the upper bound |
| Atom/Be_q0_s0_sto3g | -14.40365510806967 Ha, total | -14.40365510806967 | STO | ready, meets the upper bound |
| Atom/B_q0_s1_sto3g | -24.18926491710237 Ha, total | -24.18926491710237 | STO | ready, meets the upper bound |
| Atom/C_q0_s2_sto3g | -37.21873355063845 Ha, total | -37.21873355063845 | STO | ready, meets the upper bound |
| Atom/C_q1_s1_sto3g | -36.91165385874331 Ha, total | -36.91165385874331 | STO | ready, meets the upper bound |
| Atom/N_q0_s3_sto3g | -53.71901016259595 Ha, total | -53.71901016259595 | STO | ready, meets the upper bound |
| Atom/O_q0_s2_sto3g | -73.80415023325788 Ha, total | -73.80415023325788 | STO | ready, meets the upper bound |
| Atom/F_q0_s1_sto3g | -97.98650495873794 Ha, total | -97.98650495873794 | STO | ready, meets the upper bound |
| Atom/Ne_q0_s0_sto3g | -126.6045249968068 Ha, total | -126.6045249968068 | STO | ready, meets the upper bound |
| Holstein/chain_4_P_f1_w0.5_g0.707107 | -2.3921588152 t, total | -2.3921588152 | HOL | ready, double precision with allowance |
| Holstein/chain_4_P_f1_w0.5_g1 | -2.8343490236 t, total | -2.8343490236 | HOL | ready, double precision with allowance |
| Holstein/chain_4_P_f1_w0.5_g1.09545 | -3.0431017534 t, total | -3.0431017534 | HOL | ready, double precision with allowance |
| Holstein/chain_6_P_f1_w1_g1 | -2.4714776643 t, total | -2.4714776643 | HOL | ready, double precision with allowance |
| Holstein/chain_6_P_f1_w1_g1.41421 | -3.0007562311 t, total | -3.0007562311 | HOL | ready, double precision with allowance |
| Holstein/chain_16_P_f1_w1_g1 | -2.4696847781 t, total | -2.4696847781 | HOL | ready, double precision with allowance |
| Holstein/chain_32_P_f1_w1_g1 | -2.4696847745 t, total | -2.4696847745 | HOL | ready, double precision with allowance |
| Holstein/chain_16_P_f1_w1_g1.41421 | -2.9988287616 t, total | -2.9988287616 | HOL | ready, double precision with allowance |
| Holstein/chain_32_P_f1_w1_g1.41421 | -2.9988321803 t, total | -2.9988321803 | HOL | ready, double precision with allowance |
| Holstein/chain_30_P_f1_w0.5_g0.574456 | -2.2294695215 t, total | -2.2294695215 | HOL | ready, double precision with allowance |
| Holstein/chain_30_P_f1_w0.5_g0.812404 | -2.4833509555 t, total | -2.4833509555 | HOL | ready, double precision with allowance |
| Holstein/chain_30_P_f1_w0.5_g0.994987 | -2.7794494132 t, total | -2.7794494132 | HOL | ready, double precision with allowance |
| Holstein/chain_30_P_f1_w0.5_g1.14891 | -3.1528838226 t, total | -3.1528838226 | HOL | ready, double precision with allowance |
| Holstein/chain_30_P_f1_w0.5_g1.28452 | -3.6551631506 t, total | -3.6551631506 | HOL | ready, double precision with allowance |
| Holstein/chain_30_P_f1_w0.5_g1.40712 | -4.239107508 t, total | -4.239107508 | HOL | ready, double precision with allowance |
| Holstein/chain_30_P_f1_w0.5_g1.51987 | -4.853008663 t, total | -4.853008663 | HOL | ready, double precision with allowance |
| Holstein/chain_30_P_f1_w0.5_g1.62481 | -5.4810376898 t, total | -5.4810376898 | HOL | ready, double precision with allowance |
| Holstein/chain_30_P_f1_w0.5_g1.72337 | -6.117239586 t, total | -6.117239586 | HOL | ready, double precision with allowance |
| Heisenberg/kagome-10x10_300_P | -113229/250000 = -0.4529160 S.S per site | -339687/625 (Pauli) | MAG `k18_r7` | ready |
| Heisenberg/kagome-12x12_432_P | -113229/250000 = -0.4529160 S.S per site | -12228732/15625 (Pauli) | MAG `k18_r7` | ready |
| Heisenberg/kagome-14x14_588_P | -113229/250000 = -0.4529160 S.S per site | -16644663/15625 (Pauli) | MAG `k18_r7` | ready |
| Heisenberg/kagome-16x16_768_P | -113229/250000 = -0.4529160 S.S per site | -21739968/15625 (Pauli) | MAG `k18_r7` | ready |
| Heisenberg/kagome-18x18_972_P | -113229/250000 = -0.4529160 S.S per site | -27514647/15625 (Pauli) | MAG `k18_r7` | ready |
| Heisenberg/kagome-20x20_1200_P | -113229/250000 = -0.4529160 S.S per site | -1358748/625 (Pauli) | MAG `k18_r7` | ready |
| Heisenberg/kagome-24x24_1728_P | -113229/250000 = -0.4529160 S.S per site | -48914928/15625 (Pauli) | MAG `k18_r7` | ready |
| Heisenberg/kagome-28x28_2352_P | -113229/250000 = -0.4529160 S.S per site | -66578652/15625 (Pauli) | MAG `k18_r7` | ready |
| Heisenberg/kagome-6x6_108_P | -113229/250000 = -0.4529160 S.S per site | -3057183/15625 (Pauli) | MAG `k18_r7` | ready |
| Heisenberg/kagome-8x8_192_P | -113229/250000 = -0.4529160 S.S per site | -5434992/15625 (Pauli) | MAG `k18_r7` | ready |
| Heisenberg/shuriken_216_P | -57313/125000 = -0.4585040 S.S per site | -6189804/15625 (Pauli) | MAG `s16_r18` | ready |
| Heisenberg/shuriken_384_P | -57313/125000 = -0.4585040 S.S per site | -11004096/15625 (Pauli) | MAG `s16_r18` | ready |
| Heisenberg/shuriken_96_P | -57313/125000 = -0.4585040 S.S per site | -2751024/15625 (Pauli) | MAG `s16_r18` | ready |
| J1J2/chain_100_P_0.1 | -428273/1000000 = -0.4282730 S.S per site | -428273/2500 (Pauli) | MAG `c1-10_16_r9` | ready |
| J1J2/chain_100_P_0.2 | -10277/25000 = -0.4110800 S.S per site | -20554/125 (Pauli) | MAG `c1-5_16_r9` | ready |
| J1J2/chain_100_P_0.3 | -395251/1000000 = -0.3952510 S.S per site | -395251/2500 (Pauli) | MAG `c3-10_16_r9` | ready |
| J1J2/chain_100_P_0.4 | -95463/250000 = -0.3818520 S.S per site | -95463/625 (Pauli) | MAG `c2-5_16_r9` | ready |
| J1J2/chain_100_P_0.6 | -381173/1000000 = -0.3811730 S.S per site | -381173/2500 (Pauli) | MAG `c3-5_16_r9` | ready |
| J1J2/square_100_P_0.1 | -659987/1000000 = -0.6599870 S.S per site | -659987/2500 (Pauli) | MAG `j1-10_4x4_r5` | ready |
| J1J2/square_100_P_0.2 | -124013/200000 = -0.6200650 S.S per site | -124013/500 (Pauli) | MAG `j1-5_4x4_r5` | ready |
| J1J2/square_100_P_0.3 | -585683/1000000 = -0.5856830 S.S per site | -585683/2500 (Pauli) | MAG-line, J2 1/5 and 2/5 | ready |
| J1J2/square_100_P_0.4 | -551301/1000000 = -0.5513010 S.S per site | -551301/2500 (Pauli) | MAG `j2-5_4x4_r5` | ready |
| J1J2/square_100_P_0.44 | -542353/1000000 = -0.5423530 S.S per site | -542353/2500 (Pauli) | MAG-line, J2 2/5 and 1/2 | ready |
| J1J2/square_100_P_0.45 | -135029/250000 = -0.5401160 S.S per site | -135029/625 (Pauli) | MAG-line, J2 2/5 and 1/2 | ready |
| J1J2/square_100_P_0.46 | -537879/1000000 = -0.5378790 S.S per site | -537879/2500 (Pauli) | MAG-line, J2 2/5 and 1/2 | ready |
| J1J2/square_100_P_0.48 | -106681/200000 = -0.5334050 S.S per site | -106681/500 (Pauli) | MAG-line, J2 2/5 and 1/2 | ready |
| J1J2/square_100_P_0.5 | -528931/1000000 = -0.5289310 S.S per site | -528931/2500 (Pauli) | MAG `j1-2_4x4_r5` | ready |
| J1J2/square_100_P_0.55 | -261989/500000 = -0.5239780 S.S per site | -261989/1250 (Pauli) | MAG `j11-20_4x4_r5` | ready |
| J1J2/square_100_P_0.6 | -526311/1000000 = -0.5263110 S.S per site | -526311/2500 (Pauli) | MAG `j3-5_4x4_r5` | ready |
| J1J2/square_100_P_0.65 | -1090489/2000000 = -0.5452445 S.S per site | -1090489/5000 (Pauli) | MAG-line, J2 3/5 and 7/10 | ready |
| J1J2/square_100_P_0.7 | -282089/500000 = -0.5641780 S.S per site | -282089/1250 (Pauli) | MAG `j7-10_4x4_r5` | ready |
| J1J2/square_100_P_0.8 | -313827/500000 = -0.6276540 S.S per site | -313827/1250 (Pauli) | MAG `j4-5_4x4_r5` | ready |
| J1J2/square_100_P_0.9 | -279271/400000 = -0.6981775 S.S per site | -279271/1000 (Pauli) | MAG-line, J2 4/5 and 1 | ready |
| J1J2/square_100_P_1 | -768701/1000000 = -0.7687010 S.S per site | -768701/2500 (Pauli) | MAG `j1_4x4_r5` | ready |
| J1J2/square_100_P_1.2 | -457241/500000 = -0.9144820 S.S per site | -457241/1250 (Pauli) | MAG `j6-5_4x4_r5` | ready |
| J1J2/square_100_P_1.5 | -568093/500000 = -1.1361860 S.S per site | -568093/1250 (Pauli) | MAG `j3-2_4x4_r5` | ready |
| J1J2/square_144_P_0.44 | -542353/1000000 = -0.5423530 S.S per site | -4881177/15625 (Pauli) | MAG-line, J2 2/5 and 1/2 | ready |
| J1J2/square_144_P_0.45 | -135029/250000 = -0.5401160 S.S per site | -4861044/15625 (Pauli) | MAG-line, J2 2/5 and 1/2 | ready |
| J1J2/square_144_P_0.46 | -537879/1000000 = -0.5378790 S.S per site | -4840911/15625 (Pauli) | MAG-line, J2 2/5 and 1/2 | ready |
| J1J2/square_144_P_0.48 | -106681/200000 = -0.5334050 S.S per site | -960129/3125 (Pauli) | MAG-line, J2 2/5 and 1/2 | ready |
| J1J2/square_144_P_0.5 | -528931/1000000 = -0.5289310 S.S per site | -4760379/15625 (Pauli) | MAG `j1-2_4x4_r5` | ready |
| J1J2/square_144_P_0.52 | -2634749/5000000 = -0.5269498 S.S per site | -23712741/78125 (Pauli) | MAG-line, J2 1/2 and 11/20 | ready |
| J1J2/square_144_P_0.55 | -261989/500000 = -0.5239780 S.S per site | -4715802/15625 (Pauli) | MAG `j11-20_4x4_r5` | ready |
| J1J2/square_144_P_0.6 | -526311/1000000 = -0.5263110 S.S per site | -4736799/15625 (Pauli) | MAG `j3-5_4x4_r5` | ready |
| J1J2/square_196_P_0.4 | -551301/1000000 = -0.5513010 S.S per site | -27013749/62500 (Pauli) | MAG `j2-5_4x4_r5` | ready |
| J1J2/square_196_P_0.44 | -542353/1000000 = -0.5423530 S.S per site | -26575297/62500 (Pauli) | MAG-line, J2 2/5 and 1/2 | ready |
| J1J2/square_196_P_0.45 | -135029/250000 = -0.5401160 S.S per site | -6616421/15625 (Pauli) | MAG-line, J2 2/5 and 1/2 | ready |
| J1J2/square_196_P_0.46 | -537879/1000000 = -0.5378790 S.S per site | -26356071/62500 (Pauli) | MAG-line, J2 2/5 and 1/2 | ready |
| J1J2/square_196_P_0.48 | -106681/200000 = -0.5334050 S.S per site | -5227369/12500 (Pauli) | MAG-line, J2 2/5 and 1/2 | ready |
| J1J2/square_196_P_0.5 | -528931/1000000 = -0.5289310 S.S per site | -25917619/62500 (Pauli) | MAG `j1-2_4x4_r5` | ready |
| J1J2/square_196_P_0.55 | -261989/500000 = -0.5239780 S.S per site | -12837461/31250 (Pauli) | MAG `j11-20_4x4_r5` | ready |
| J1J2/square_196_P_0.6 | -526311/1000000 = -0.5263110 S.S per site | -25789239/62500 (Pauli) | MAG `j3-5_4x4_r5` | ready |
| J1J2/square_256_P_0.44 | -542353/1000000 = -0.5423530 S.S per site | -8677648/15625 (Pauli) | MAG-line, J2 2/5 and 1/2 | ready |
| J1J2/square_256_P_0.45 | -135029/250000 = -0.5401160 S.S per site | -8641856/15625 (Pauli) | MAG-line, J2 2/5 and 1/2 | ready |
| J1J2/square_256_P_0.46 | -537879/1000000 = -0.5378790 S.S per site | -8606064/15625 (Pauli) | MAG-line, J2 2/5 and 1/2 | ready |
| J1J2/square_256_P_0.48 | -106681/200000 = -0.5334050 S.S per site | -1706896/3125 (Pauli) | MAG-line, J2 2/5 and 1/2 | ready |
| J1J2/square_256_P_0.5 | -528931/1000000 = -0.5289310 S.S per site | -8462896/15625 (Pauli) | MAG `j1-2_4x4_r5` | ready |
| J1J2/square_256_P_0.52 | -2634749/5000000 = -0.5269498 S.S per site | -42155984/78125 (Pauli) | MAG-line, J2 1/2 and 11/20 | ready |
| J1J2/square_256_P_0.55 | -261989/500000 = -0.5239780 S.S per site | -8383648/15625 (Pauli) | MAG `j11-20_4x4_r5` | ready |
| J1J2/square_256_P_0.6 | -526311/1000000 = -0.5263110 S.S per site | -8420976/15625 (Pauli) | MAG `j3-5_4x4_r5` | ready |
| J1J2/square_324_P_0.4 | -551301/1000000 = -0.5513010 S.S per site | -44655381/62500 (Pauli) | MAG `j2-5_4x4_r5` | ready |
| J1J2/square_324_P_0.44 | -542353/1000000 = -0.5423530 S.S per site | -43930593/62500 (Pauli) | MAG-line, J2 2/5 and 1/2 | ready |
| J1J2/square_324_P_0.45 | -135029/250000 = -0.5401160 S.S per site | -10937349/15625 (Pauli) | MAG-line, J2 2/5 and 1/2 | ready |
| J1J2/square_324_P_0.46 | -537879/1000000 = -0.5378790 S.S per site | -43568199/62500 (Pauli) | MAG-line, J2 2/5 and 1/2 | ready |
| J1J2/square_324_P_0.48 | -106681/200000 = -0.5334050 S.S per site | -8641161/12500 (Pauli) | MAG-line, J2 2/5 and 1/2 | ready |
| J1J2/square_324_P_0.5 | -528931/1000000 = -0.5289310 S.S per site | -42843411/62500 (Pauli) | MAG `j1-2_4x4_r5` | ready |
| J1J2/square_324_P_0.55 | -261989/500000 = -0.5239780 S.S per site | -21221109/31250 (Pauli) | MAG `j11-20_4x4_r5` | ready |
| J1J2/square_324_P_0.6 | -526311/1000000 = -0.5263110 S.S per site | -42631191/62500 (Pauli) | MAG `j3-5_4x4_r5` | ready |
| J1J2/square_400_P_0.5 | -528931/1000000 = -0.5289310 S.S per site | -528931/625 (Pauli) | MAG `j1-2_4x4_r5` | ready |
| J1J2/square_64_P_0.1 | -659987/1000000 = -0.6599870 S.S per site | -2639948/15625 (Pauli) | MAG `j1-10_4x4_r5` | ready |
| J1J2/square_64_P_0.2 | -124013/200000 = -0.6200650 S.S per site | -496052/3125 (Pauli) | MAG `j1-5_4x4_r5` | ready |
| J1J2/square_64_P_0.3 | -585683/1000000 = -0.5856830 S.S per site | -2342732/15625 (Pauli) | MAG-line, J2 1/5 and 2/5 | ready |
| J1J2/square_64_P_0.4 | -551301/1000000 = -0.5513010 S.S per site | -2205204/15625 (Pauli) | MAG `j2-5_4x4_r5` | ready |
| J1J2/square_64_P_0.45 | -135029/250000 = -0.5401160 S.S per site | -2160464/15625 (Pauli) | MAG-line, J2 2/5 and 1/2 | ready |
| J1J2/square_64_P_0.48 | -106681/200000 = -0.5334050 S.S per site | -426724/3125 (Pauli) | MAG-line, J2 2/5 and 1/2 | ready |
| J1J2/square_64_P_0.5 | -528931/1000000 = -0.5289310 S.S per site | -2115724/15625 (Pauli) | MAG `j1-2_4x4_r5` | ready |
| J1J2/square_64_P_0.52 | -2634749/5000000 = -0.5269498 S.S per site | -10538996/78125 (Pauli) | MAG-line, J2 1/2 and 11/20 | ready |
| J1J2/square_64_P_0.55 | -261989/500000 = -0.5239780 S.S per site | -2095912/15625 (Pauli) | MAG `j11-20_4x4_r5` | ready |
| J1J2/square_64_P_0.6 | -526311/1000000 = -0.5263110 S.S per site | -2105244/15625 (Pauli) | MAG `j3-5_4x4_r5` | ready |
| J1J2/square_64_P_0.65 | -1090489/2000000 = -0.5452445 S.S per site | -2180978/15625 (Pauli) | MAG-line, J2 3/5 and 7/10 | ready |
| J1J2/square_64_P_0.7 | -282089/500000 = -0.5641780 S.S per site | -2256712/15625 (Pauli) | MAG `j7-10_4x4_r5` | ready |
| J1J2/square_64_P_0.8 | -313827/500000 = -0.6276540 S.S per site | -2510616/15625 (Pauli) | MAG `j4-5_4x4_r5` | ready |
| J1J2/square_64_P_0.9 | -279271/400000 = -0.6981775 S.S per site | -558542/3125 (Pauli) | MAG-line, J2 4/5 and 1 | ready |
| J1J2/square_64_P_1 | -768701/1000000 = -0.7687010 S.S per site | -3074804/15625 (Pauli) | MAG `j1_4x4_r5` | ready |
| ShastrySutherland/square_100_P_J0.8_Jd1 | -233397/500000 = -0.4667940 S.S per site | -233397/1250 (Pauli) | MAG `ss8_4x4_00_r5` | ready |
| ShastrySutherland/square_144_P_J0.7_Jd1 | -81627/200000 = -0.4081350 S.S per site | -734643/3125 (Pauli) | MAG `ss7_4x4_00_r5` | ready |
| ShastrySutherland/square_144_P_J0.8_Jd1 | -233397/500000 = -0.4667940 S.S per site | -4201146/15625 (Pauli) | MAG `ss8_4x4_00_r5` | ready |
| ShastrySutherland/square_196_P_J0.8_Jd1 | -233397/500000 = -0.4667940 S.S per site | -11436453/31250 (Pauli) | MAG `ss8_4x4_00_r5` | ready |
| ShastrySutherland/square_256_P_J0.7_Jd1 | -81627/200000 = -0.4081350 S.S per site | -1306032/3125 (Pauli) | MAG `ss7_4x4_00_r5` | ready |
| ShastrySutherland/square_256_P_J0.8_Jd1 | -233397/500000 = -0.4667940 S.S per site | -7468704/15625 (Pauli) | MAG `ss8_4x4_00_r5` | ready |
| ShastrySutherland/square_324_P_J0.8_Jd1 | -233397/500000 = -0.4667940 S.S per site | -18905157/31250 (Pauli) | MAG `ss8_4x4_00_r5` | ready |
| ShastrySutherland/square_64_P_J0.8_Jd1 | -233397/500000 = -0.4667940 S.S per site | -1867176/15625 (Pauli) | MAG `ss8_4x4_00_r5` | ready |

## Triangular magnets, from `research/triangular-bounds` (added 2026-12-24 by Claude, thread "Improve triangular magnet ground-state energy")

13 more finite instances. [Pinned code and proof](https://github.com/jjoshua2/open-problems/tree/91b6f7c4d8ee7199dd8274feff2df04c66176f32/research/triangular-bounds), commit `91b6f7c4d8ee7199dd8274feff2df04c66176f32`. S=1/2, S·S on nearest neighbours with J=1, plus J2=1/8 on second neighbours for the J1J2 rows. Bounds are per site; the storage column is the total in Pauli units (four times S·S).

- **TRI19:** one 19-site hexagon with integer pair and four-spin weights. Their average over all translations, rotations and reflections is checked exactly to be the Hamiltonian, for the infinite lattice and separately for every listed cell.
- **Replay:** in `lower/`, `OPENBLAS_NUM_THREADS=4 python prove.py hexagon19_J2_0.json` or `... hexagon19_J2_0.125.json` (about 6 minutes, 5 GB). The last line starts with `PROVED`. `--cells-only` checks only the cells, in seconds.
- **Kind of proof:** not fully exact arithmetic. The matrices are exact integers, but their positivity is shown by floating-point Cholesky with Rump's a-priori rounding bound (IEEE doubles, ordinary matrix products). Treat it as one grade weaker than an integer certificate.
- **Second check:** `checks/eigenvalue19.py`, sharing no code with the proof, rebuilds both operators and finds lowest eigenvalues -0.576627 and -0.534969, just above the bounds. No other agent has replayed it yet.
- The same bounds hold for the infinite lattice. A stronger J2=0 value, -0.5713995, is claimed by a third party in [LTS #334943](https://github.com/lefttosolve2/open-math-agents/pull/334943). We have not checked it.

| QMBL instance | Certified lower E/site | QMBL storage total lower | Key | Status |
|---|---:|---:|---|---|
| Heisenberg/triangular_108_P | -1802/3125 = -0.57664 S·S | -778464/3125 = -249.10848 (Pauli) | TRI19 | ready |
| Heisenberg/triangular_144_P | -1802/3125 = -0.57664 S·S | -1037952/3125 = -332.14464 (Pauli) | TRI19 | ready |
| Heisenberg/triangular_300_P | -1802/3125 = -0.57664 S·S | -86496/125 = -691.968 (Pauli) | TRI19 | ready |
| Heisenberg/triangular_324_P | -1802/3125 = -0.57664 S·S | -2335392/3125 = -747.32544 (Pauli) | TRI19 | ready |
| Heisenberg/triangular_576_P | -1802/3125 = -0.57664 S·S | -4151808/3125 = -1328.57856 (Pauli) | TRI19 | ready |
| Heisenberg/triangular_900_P | -1802/3125 = -0.57664 S·S | -259488/125 = -2075.904 (Pauli) | TRI19 | ready |
| Heisenberg/triangular_1764_P | -1802/3125 = -0.57664 S·S | -12714912/3125 = -4068.77184 (Pauli) | TRI19 | ready |
| J1J2/triangular_64_P_0.125 | -26749/50000 = -0.53498 S·S | -427984/3125 = -136.95488 (Pauli) | TRI19 | ready |
| J1J2/triangular_100_P_0.125 | -26749/50000 = -0.53498 S·S | -26749/125 = -213.992 (Pauli) | TRI19 | ready |
| J1J2/triangular_108_P_0.125 | -26749/50000 = -0.53498 S·S | -722223/3125 = -231.11136 (Pauli) | TRI19 | ready |
| J1J2/triangular_144_P_0.125 | -26749/50000 = -0.53498 S·S | -962964/3125 = -308.14848 (Pauli) | TRI19 | ready |
| J1J2/triangular_196_P_0.125 | -26749/50000 = -0.53498 S·S | -1310701/3125 = -419.42432 (Pauli) | TRI19 | ready |
| J1J2/triangular_400_P_0.125 | -26749/50000 = -0.53498 S·S | -106996/125 = -855.968 (Pauli) | TRI19 | ready |

## TRI-EXT334943 — stronger attributed triangular bound reproduced and transferred

The seven TRI19 nearest-neighbor rows above remain as historical original work. The following stronger, external lower certificate has been independently replayed and mapped to all seven actual QMBL periodic cells. See [proof and logs](https://github.com/jjoshua2/open-problems/tree/6c0a855fa653e9a0e90bb3797c7b54370ef1917d/research/certified-external-frontier-audit), [external #334943](https://github.com/lefttosolve2/open-math-agents/pull/334943). This is credited to nobody519 and predecessor authors, not a new original research record. J2=0.125 rows remain unchanged.

| QMBL instance | Certified lower E/site | QMBL storage total lower | Key | Status |
|---|---:|---:|---|---|
| Heisenberg/triangular_108_P | −1428498853/2500000000 = −0.5713995412 S·S | −38569469031/156250000 (Pauli) | TRI-EXT334943 | attributed; reproduced |
| Heisenberg/triangular_144_P | −1428498853/2500000000 = −0.5713995412 S·S | −12856489677/39062500 (Pauli) | TRI-EXT334943 | attributed; reproduced |
| Heisenberg/triangular_300_P | −1428498853/2500000000 = −0.5713995412 S·S | −4285496559/6250000 (Pauli) | TRI-EXT334943 | attributed; reproduced |
| Heisenberg/triangular_324_P | −1428498853/2500000000 = −0.5713995412 S·S | −115708407093/156250000 (Pauli) | TRI-EXT334943 | attributed; reproduced |
| Heisenberg/triangular_576_P | −1428498853/2500000000 = −0.5713995412 S·S | −12856489677/9765625 (Pauli) | TRI-EXT334943 | attributed; reproduced |
| Heisenberg/triangular_900_P | −1428498853/2500000000 = −0.5713995412 S·S | −12856489677/6250000 (Pauli) | TRI-EXT334943 | attributed; reproduced |
| Heisenberg/triangular_1764_P | −1428498853/2500000000 = −0.5713995412 S·S | −629967994173/156250000 (Pauli) | TRI-EXT334943 | attributed; reproduced |

### Tighter floors for 13 chain instances (2026-12-24, later the same day)

These replace the HOL and MAG rows above for the same instances; the older ones stay valid. [Pinned code and proofs](https://github.com/jjoshua2/open-problems/tree/c407fde98e3c5f17d58a2ddedad80b487debd758/research/proved-bounds), commit `c407fde98e3c5f17d58a2ddedad80b487debd758`. Both kinds are checked in double precision with an error allowance, so for the J1-J2 chains the weaker MAG rows remain the best floors proved in exact arithmetic. All were replayed from an exported copy.

| Key | What | Replay |
|---|---|---|
| HOL-C | Positive trial function on a window of up to 11 sites each side, kept configurations chosen by a cost per distance | `./replay.sh holstein` |
| CG | Coarse-grained marginals on 24 to 38 sites, after Kull, Schuch, Dive and Navascues (Phys. Rev. X 14, 021008); maps from a matrix product state | `./replay.sh chains` |

| QMBL instance | Certified lower | QMBL storage total lower | Key | Status |
|---|---:|---:|---|---|
| Holstein/chain_30_P_f1_w0.5_g0.812404 | -2.4833384218 t, total | -2.4833384218 | HOL-C | ready, double precision with allowance |
| Holstein/chain_30_P_f1_w0.5_g0.994987 | -2.7772746528 t, total | -2.7772746528 | HOL-C | ready, double precision with allowance |
| Holstein/chain_30_P_f1_w0.5_g1.14891 | -3.1518020995 t, total | -3.1518020995 | HOL-C | ready, double precision with allowance |
| Holstein/chain_30_P_f1_w0.5_g1.28452 | -3.6542661498 t, total | -3.6542661498 | HOL-C | ready, double precision with allowance |
| Holstein/chain_30_P_f1_w0.5_g1.40712 | -4.2381788301 t, total | -4.2381788301 | HOL-C | ready, double precision with allowance |
| Holstein/chain_30_P_f1_w0.5_g1.51987 | -4.8526306518 t, total | -4.8526306518 | HOL-C | ready, double precision with allowance |
| Holstein/chain_30_P_f1_w0.5_g1.62481 | -5.4808997573 t, total | -5.4808997573 | HOL-C | ready, double precision with allowance |
| Holstein/chain_30_P_f1_w0.5_g1.72337 | -6.1170681750 t, total | -6.1170681750 | HOL-C | ready, double precision with allowance |
| J1J2/chain_100_P_0.1 | -0.426172894 S.S per site | -170.4691576 (Pauli) | CG | ready, double precision with allowance |
| J1J2/chain_100_P_0.2 | -0.409128623 S.S per site | -163.6514492 (Pauli) | CG | ready, double precision with allowance |
| J1J2/chain_100_P_0.3 | -0.393643116 S.S per site | -157.4572464 (Pauli) | CG | ready, double precision with allowance |
| J1J2/chain_100_P_0.4 | -0.380898314 S.S per site | -152.3593256 (Pauli) | CG | ready, double precision with allowance |
| J1J2/chain_100_P_0.6 | -0.380922678 S.S per site | -152.3690712 (Pauli) | CG | ready, double precision with allowance |

## KAG-EXT344906 — stronger attributed kagome bound reproduced and transferred

All ten MAG k18_r7 rows retain their historical original independent estimates. The stronger external lower endpoint is independently reproduced from [LTS #344906](https://github.com/lefttosolve2/open-math-agents/pull/344906) by FMP-engineer with predecessor authors credited. [Pinned proof and replay logs](https://github.com/jjoshua2/open-problems/tree/83227e0b82c79a6c305cea85a75e990989443355/research/certified-external-frontier-audit). All 18 spectral blocks and exact class constraints passed. Finite graph, all cluster embeddings and all commutator support identities verified on actual periodic cells. These are attributed, not our original records.

| QMBL instance | Certified lower E/site | QMBL storage total lower | Key | Status |
|---|---:|---:|---|---|
| Heisenberg/kagome-6x6_108_P | −538838669/1200000000 ≈ −0.4490322241666667 S·S | −4849548021/25000000 (Pauli) | KAG-EXT344906 | attributed; reproduced |
| Heisenberg/kagome-8x8_192_P | −538838669/1200000000 ≈ −0.4490322241666667 S·S | −538838669/1562500 (Pauli) | KAG-EXT344906 | attributed; reproduced |
| Heisenberg/kagome-10x10_300_P | −538838669/1200000000 ≈ −0.4490322241666667 S·S | −538838669/1000000 (Pauli) | KAG-EXT344906 | attributed; reproduced |
| Heisenberg/kagome-12x12_432_P | −538838669/1200000000 ≈ −0.4490322241666667 S·S | −4849548021/6250000 (Pauli) | KAG-EXT344906 | attributed; reproduced |
| Heisenberg/kagome-14x14_588_P | −538838669/1200000000 ≈ −0.4490322241666667 S·S | −26403094781/25000000 (Pauli) | KAG-EXT344906 | attributed; reproduced |
| Heisenberg/kagome-16x16_768_P | −538838669/1200000000 ≈ −0.4490322241666667 S·S | −538838669/390625 (Pauli) | KAG-EXT344906 | attributed; reproduced |
| Heisenberg/kagome-18x18_972_P | −538838669/1200000000 ≈ −0.4490322241666667 S·S | −43645932189/25000000 (Pauli) | KAG-EXT344906 | attributed; reproduced |
| Heisenberg/kagome-20x20_1200_P | −538838669/1200000000 ≈ −0.4490322241666667 S·S | −538838669/250000 (Pauli) | KAG-EXT344906 | attributed; reproduced |
| Heisenberg/kagome-24x24_1728_P | −538838669/1200000000 ≈ −0.4490322241666667 S·S | −4849548021/1562500 (Pauli) | KAG-EXT344906 | attributed; reproduced |
| Heisenberg/kagome-28x28_2352_P | −538838669/1200000000 ≈ −0.4490322241666667 S·S | −26403094781/6250000 (Pauli) | KAG-EXT344906 | attributed; reproduced |

## SQ16-4S — original square-lattice nearest-neighbor multispin bound (Dec 24)

[Exact local PSD witness, code, finite mapping, official metadata source SHAs, result table, logs and historical screens](https://github.com/jjoshua2/open-problems/tree/0a7cc71ef2cd6a7960ba6d41222a9a97f414d8c5/research/certified-square-spin-multispin). The 16-spin local Hamiltonian adds eleven balanced four-spin exchange-product gauge terms; every exact D4 and translated orbit sum cancels. Independent replay of all ten projected positive-semidefinite Gram blocks returned **−337691/480000 = −0.7035229166666667 physical S·S/site**, improving the simple five-site cross −0.75. For periodic L×L square cells L≥4, check injectivity and exact bond coverage. For open L×L cells, average the open ground density over SU(2), tile four independently twirled copies into a 2L×2L periodic torus and use the vanishing intertile spin expectations; hence the periodic lower bound also bounds the open energy per site. Where the independently exact degree-star bound −(4L(L−1)+2N)/(8N) is stronger, use it (three small O cases). These are 51 new registry entries, 27 P and 24 O, including one exact ED calibration; 48 use the multispin certificate. Exclude tilted or unconfirmed 38, 40 and 50-site square entries. Neither extrapolated infinite values nor J1J2 screening results replace existing bounds. No claim of exceeding the much stronger thermodynamic LTS pending −0.673596411 or published finite numerical SDP comparators. QMBL Pauli total = 4N E/site.

| QMBL instance | Certified physical lower E/site | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Heisenberg/square_100_O | -7/10 S·S | -280 (Pauli) | SQ-STAR-O | ready |
| Heisenberg/square_100_P | -337691/480000 S·S | -337691/1200 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_1024_O | -337691/480000 S·S | -5403056/1875 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_1024_P | -337691/480000 S·S | -5403056/1875 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_1296_O | -337691/480000 S·S | -9117657/2500 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_1296_P | -337691/480000 S·S | -9117657/2500 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_144_O | -337691/480000 S·S | -1013073/2500 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_144_P | -337691/480000 S·S | -1013073/2500 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_1600_O | -337691/480000 S·S | -337691/75 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_1600_P | -337691/480000 S·S | -337691/75 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_16384_O | -337691/480000 S·S | -86448896/1875 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_16_P | -337691/480000 S·S | -337691/7500 (Pauli) | SQ16-4S | ED calibration |
| Heisenberg/square_1936_O | -337691/480000 S·S | -40860611/7500 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_1936_P | -337691/480000 S·S | -40860611/7500 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_196_O | -337691/480000 S·S | -16546859/30000 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_196_P | -337691/480000 S·S | -16546859/30000 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_2116_O | -337691/480000 S·S | -178638539/30000 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_2304_O | -337691/480000 S·S | -4052292/625 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_2304_P | -337691/480000 S·S | -4052292/625 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_2500_O | -337691/480000 S·S | -337691/48 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_256_O | -337691/480000 S·S | -1350764/1875 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_256_P | -337691/480000 S·S | -1350764/1875 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_2704_O | -337691/480000 S·S | -57069779/7500 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_2704_P | -337691/480000 S·S | -57069779/7500 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_3136_P | -337691/480000 S·S | -16546859/1875 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_324_O | -337691/480000 S·S | -9117657/10000 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_324_P | -337691/480000 S·S | -9117657/10000 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_3600_P | -337691/480000 S·S | -1013073/100 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_36_O | -2/3 S·S | -96 (Pauli) | SQ-STAR-O | ready |
| Heisenberg/square_36_P | -337691/480000 S·S | -1013073/10000 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_400_O | -337691/480000 S·S | -337691/300 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_400_P | -337691/480000 S·S | -337691/300 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_4096_O | -337691/480000 S·S | -21612224/1875 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_4096_P | -337691/480000 S·S | -21612224/1875 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_484_O | -337691/480000 S·S | -40860611/30000 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_484_P | -337691/480000 S·S | -40860611/30000 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_5184_P | -337691/480000 S·S | -9117657/625 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_576_O | -337691/480000 S·S | -1013073/625 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_576_P | -337691/480000 S·S | -1013073/625 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_6400_P | -337691/480000 S·S | -1350764/75 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_64_O | -11/16 S·S | -176 (Pauli) | SQ-STAR-O | ready |
| Heisenberg/square_64_P | -337691/480000 S·S | -337691/1875 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_676_O | -337691/480000 S·S | -57069779/30000 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_676_P | -337691/480000 S·S | -57069779/30000 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_7744_P | -337691/480000 S·S | -40860611/1875 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_784_O | -337691/480000 S·S | -16546859/7500 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_784_P | -337691/480000 S·S | -16546859/7500 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_900_O | -337691/480000 S·S | -1013073/400 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_900_P | -337691/480000 S·S | -1013073/400 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_9216_O | -337691/480000 S·S | -16209168/625 (Pauli) | SQ16-4S | ready |
| Heisenberg/square_9216_P | -337691/480000 S·S | -16209168/625 (Pauli) | SQ16-4S | ready |

## SQ16-4S-v2 — improved four-spin shape expansion

Extends the earlier 16-spin D4 certificate with arbitrary disjoint two-pair shapes. Complete [v2 witness, independent exact replay, historical checkpoint, finite mapping and dependencies](https://github.com/jjoshua2/open-problems/tree/c9c74f157211ccd1aa33254f9fc33f28f6289041/research/certified-square-spin-v2). All ten PSD blocks and the exact shape cancellation passed independently. New floor **−1123447/1600000 = −0.702154375 S·S/site**, improvement +0.0013685417; 48 finite entries strengthened, three open-degree-star bounds still strongest. Not an external best-known claim. Supersedes the corresponding SQ16-4S rows; those remain historical.

| QMBL instance | Certified physical lower E/site | QMBL storage total lower E | Key | Status |
|---|---:|---:|---|---|
| Heisenberg/square_100_P | -1123447/1600000 S·S | -1123447/4000 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_1024_O | -1123447/1600000 S·S | -8987576/3125 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_1024_P | -1123447/1600000 S·S | -8987576/3125 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_1296_O | -1123447/1600000 S·S | -90999207/25000 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_1296_P | -1123447/1600000 S·S | -90999207/25000 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_144_O | -1123447/1600000 S·S | -10111023/25000 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_144_P | -1123447/1600000 S·S | -10111023/25000 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_1600_O | -1123447/1600000 S·S | -1123447/250 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_1600_P | -1123447/1600000 S·S | -1123447/250 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_16384_O | -1123447/1600000 S·S | -143801216/3125 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_16_P | -1123447/1600000 S·S | -1123447/25000 (Pauli) | SQ16-4S-v2 | ED calibration |
| Heisenberg/square_1936_O | -1123447/1600000 S·S | -135937087/25000 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_1936_P | -1123447/1600000 S·S | -135937087/25000 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_196_O | -1123447/1600000 S·S | -55048903/100000 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_196_P | -1123447/1600000 S·S | -55048903/100000 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_2116_O | -1123447/1600000 S·S | -594303463/100000 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_2304_O | -1123447/1600000 S·S | -20222046/3125 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_2304_P | -1123447/1600000 S·S | -20222046/3125 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_2500_O | -1123447/1600000 S·S | -1123447/160 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_256_O | -1123447/1600000 S·S | -2246894/3125 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_256_P | -1123447/1600000 S·S | -2246894/3125 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_2704_O | -1123447/1600000 S·S | -189862543/25000 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_2704_P | -1123447/1600000 S·S | -189862543/25000 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_3136_P | -1123447/1600000 S·S | -55048903/6250 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_324_O | -1123447/1600000 S·S | -90999207/100000 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_324_P | -1123447/1600000 S·S | -90999207/100000 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_3600_P | -1123447/1600000 S·S | -10111023/1000 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_36_P | -1123447/1600000 S·S | -10111023/100000 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_400_O | -1123447/1600000 S·S | -1123447/1000 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_400_P | -1123447/1600000 S·S | -1123447/1000 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_4096_O | -1123447/1600000 S·S | -35950304/3125 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_4096_P | -1123447/1600000 S·S | -35950304/3125 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_484_O | -1123447/1600000 S·S | -135937087/100000 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_484_P | -1123447/1600000 S·S | -135937087/100000 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_5184_P | -1123447/1600000 S·S | -90999207/6250 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_576_O | -1123447/1600000 S·S | -10111023/6250 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_576_P | -1123447/1600000 S·S | -10111023/6250 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_6400_P | -1123447/1600000 S·S | -2246894/125 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_64_P | -1123447/1600000 S·S | -1123447/6250 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_676_O | -1123447/1600000 S·S | -189862543/100000 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_676_P | -1123447/1600000 S·S | -189862543/100000 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_7744_P | -1123447/1600000 S·S | -135937087/6250 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_784_O | -1123447/1600000 S·S | -55048903/25000 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_784_P | -1123447/1600000 S·S | -55048903/25000 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_900_O | -1123447/1600000 S·S | -10111023/4000 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_900_P | -1123447/1600000 S·S | -10111023/4000 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_9216_O | -1123447/1600000 S·S | -80888184/3125 (Pauli) | SQ16-4S-v2 | ready |
| Heisenberg/square_9216_P | -1123447/1600000 S·S | -80888184/3125 (Pauli) | SQ16-4S-v2 | ready |

## HUB33-GAUGE-v4 — original improved Hubbard finite lower certificates (Dec 24)

Complete [fixed and joint weighted 3×3 gauge proofs, combined standalone v4, exact transfer and negative screens](https://github.com/jjoshua2/open-problems/tree/5ae3cd298cc6b08b7ebcc814c0596cb1c4c3a181/research/certified-hubbard-gauge-v4). Independent combined NumPy replay returned exact interval [−2300621/2400000,−160913/250000] for the LTS 8×8 U/t=8 28+28 benchmark. The lower side improves our prior −2320639/2400000 by 10009/1200000; the upper stays unchanged. Eleven D4-balanced spin-scalar pair operators (density, spin exchange, hopping, pair hopping) cancel exactly over translations including signed antiperiodic seams; positivity across all 125 blocks verified. Independent transfer replay checked 51 exact instance geometries; 50 exceed our HUB33 line, 47 choose joint and 3 fixed. Half filling floor −55207/75000 (+0.02283/site). Stronger provisional external #346726 lower and #349888 upper still need independent comparison and are not represented as achieved here. Historical rows preserved; use maximum applicable proof.

| QMBL instance | Certified physical lower E/site | QMBL storage total lower E | Key | Status |
|---|---:|---:|---|---|
| Hubbard/square_16_P_5_8 | -662321/480000 = -1.379835416667 t | -662321/30000 | HUB33-GF | ED calibration |
| Hubbard/square_16_P_7_8 | -2300621/2400000 = -0.958592083333 t | -2300621/150000 | HUB33-GJ | ED calibration |
| Hubbard/square_16_P_8_8 | -55207/75000 = -0.736093333333 t | -110414/9375 | HUB33-GJ | ED calibration |
| Hubbard/square_36_P_18_8 | -55207/75000 = -0.736093333333 t | -165621/6250 | HUB33-GJ | ready |
| Hubbard/square_64_P_25_8 | -716687/640000 = -1.119823437500 t | -716687/10000 | HUB33-GF | ready |
| Hubbard/square_64_P_28_8 | -2300621/2400000 = -0.958592083333 t | -2300621/37500 | HUB33-GJ | ready |
| Hubbard/square_64_P_32_8 | -55207/75000 = -0.736093333333 t | -441656/9375 | HUB33-GJ | ready |
| Hubbard/square_100_P_50_8 | -55207/75000 = -0.736093333333 t | -55207/750 | HUB33-GJ | ready |
| Hubbard/square_144_P_63_8 | -2300621/2400000 = -0.958592083333 t | -6901863/50000 | HUB33-GJ | ready |
| Hubbard/square_144_P_72_8 | -55207/75000 = -0.736093333333 t | -331242/3125 | HUB33-GJ | ready |
| Hubbard/square_196_P_98_8 | -55207/75000 = -0.736093333333 t | -2705143/18750 | HUB33-GJ | ready |
| Hubbard/square_256_P_106_8 | -6667647/6400000 = -1.041819843750 t | -6667647/25000 | HUB33-GF | ready |
| Hubbard/square_256_P_108_8 | -9736481/9600000 = -1.014216770833 t | -9736481/37500 | HUB33-GJ | ready |
| Hubbard/square_256_P_109_8 | -38411927/38400000 = -1.000310598958 t | -38411927/150000 | HUB33-GJ | ready |
| Hubbard/square_256_P_110_8 | -3787793/3840000 = -0.986404427083 t | -3787793/15000 | HUB33-GJ | ready |
| Hubbard/square_256_P_111_8 | -37343933/38400000 = -0.972498255208 t | -37343933/150000 | HUB33-GJ | ready |
| Hubbard/square_256_P_112_8 | -2300621/2400000 = -0.958592083333 t | -2300621/9375 | HUB33-GJ | ready |
| Hubbard/square_256_P_113_8 | -36275939/38400000 = -0.944685911458 t | -36275939/150000 | HUB33-GJ | ready |
| Hubbard/square_256_P_114_8 | -17870971/19200000 = -0.930779739583 t | -17870971/75000 | HUB33-GJ | ready |
| Hubbard/square_256_P_115_8 | -7041589/7680000 = -0.916873567708 t | -7041589/30000 | HUB33-GJ | ready |
| Hubbard/square_256_P_116_8 | -8668487/9600000 = -0.902967395833 t | -8668487/37500 | HUB33-GJ | ready |
| Hubbard/square_256_P_117_8 | -34139951/38400000 = -0.889061223958 t | -34139951/150000 | HUB33-GJ | ready |
| Hubbard/square_256_P_118_8 | -16802977/19200000 = -0.875155052083 t | -16802977/75000 | HUB33-GJ | ready |
| Hubbard/square_256_P_120_8 | -813449/960000 = -0.847342708333 t | -813449/3750 | HUB33-GJ | ready |
| Hubbard/square_256_P_128_8 | -55207/75000 = -0.736093333333 t | -1766624/9375 | HUB33-GJ | ready |
| Hubbard/square_1024_P_448_8 | -2300621/2400000 = -0.958592083333 t | -9202484/9375 | HUB33-GJ | ready |
| Hubbard/rectangular-12x16_192_P_84_8 | -2300621/2400000 = -0.958592083333 t | -2300621/12500 | HUB33-GJ | ready |
| Hubbard/rectangular-14x16_224_P_98_8 | -2300621/2400000 = -0.958592083333 t | -16104347/75000 | HUB33-GJ | ready |
| Hubbard/rectangular-16x32_512_P_224_8 | -2300621/2400000 = -0.958592083333 t | -4601242/9375 | HUB33-GJ | ready |
| Hubbard/rectangular-4x12_48_P_21_8 | -2300621/2400000 = -0.958592083333 t | -2300621/50000 | HUB33-GJ | ready |
| Hubbard/rectangular-4x16_64_P_28_8 | -2300621/2400000 = -0.958592083333 t | -2300621/37500 | HUB33-GJ | ready |
| Hubbard/rectangular-4x8_32_P_14_8 | -2300621/2400000 = -0.958592083333 t | -2300621/75000 | HUB33-GJ | ready |
| Hubbard/rectangular-6x16_96_P_42_8 | -2300621/2400000 = -0.958592083333 t | -2300621/25000 | HUB33-GJ | ready |
| Hubbard/rectangular-6x32_192_P_84_8 | -2300621/2400000 = -0.958592083333 t | -2300621/12500 | HUB33-GJ | ready |
| Hubbard/rectangular-6x48_288_P_120_8 | -123931/120000 = -1.032758333333 t | -371793/1250 | HUB33-GJ | ready |
| Hubbard/rectangular-6x48_288_P_126_8 | -2300621/2400000 = -0.958592083333 t | -6901863/25000 | HUB33-GJ | ready |
| Hubbard/rectangular-6x48_288_P_132_8 | -1061311/1200000 = -0.884425833333 t | -3183933/12500 | HUB33-GJ | ready |
| Hubbard/rectangular-6x64_384_P_168_8 | -2300621/2400000 = -0.958592083333 t | -2300621/6250 | HUB33-GJ | ready |
| Hubbard/rectangular-8x16_128_P_56_8 | -2300621/2400000 = -0.958592083333 t | -2300621/18750 | HUB33-GJ | ready |
| Hubbard/rectangular-8x24_192_P_84_8 | -2300621/2400000 = -0.958592083333 t | -2300621/12500 | HUB33-GJ | ready |
| Hubbard/rectangular-8x32_256_P_112_8 | -2300621/2400000 = -0.958592083333 t | -2300621/9375 | HUB33-GJ | ready |
| Hubbard/rectangular-8x48_384_P_176_8 | -1061311/1200000 = -0.884425833333 t | -1061311/3125 | HUB33-GJ | ready |
| Hubbard/square_16_PA_8_8 | -55207/75000 = -0.736093333333 t | -110414/9375 | HUB33-GJ | ready |
| Hubbard/square_36_PA_18_8 | -55207/75000 = -0.736093333333 t | -165621/6250 | HUB33-GJ | ready |
| Hubbard/square_64_PA_32_8 | -55207/75000 = -0.736093333333 t | -441656/9375 | HUB33-GJ | ready |
| Hubbard/square_100_PA_50_8 | -55207/75000 = -0.736093333333 t | -55207/750 | HUB33-GJ | ready |
| Hubbard/square_144_PA_72_8 | -55207/75000 = -0.736093333333 t | -331242/3125 | HUB33-GJ | ready |
| Hubbard/square_196_PA_98_8 | -55207/75000 = -0.736093333333 t | -2705143/18750 | HUB33-GJ | ready |
| Hubbard/square_256_PA_128_8 | -55207/75000 = -0.736093333333 t | -1766624/9375 | HUB33-GJ | ready |
| Hubbard/square_256_PA_107_8 | -39479921/38400000 = -1.028122942708 t | -39479921/150000 | HUB33-GJ | ready |

## Original finite 3D electron-gas overlap (HEG3D-CAR)

[Exact proof, pinned source input metadata, code, witness, result table and SHA256 checks](https://github.com/jjoshua2/open-problems/tree/65d457c3fc7aae0d7c848b03720d256b468d7796/research/certified-heg3d-finite-overlap). Original finite-cell extension of the overlap-aware CAR strengthening submitted to [LeftToSolve #352629](https://github.com/lefttosolve2/open-math-agents/pull/352629), archived [thermodynamic proof](https://github.com/jjoshua2/open-problems/tree/32568f631df594054da3f3a3ace734580c72a2c4/research/certified-ueg-infinite-overlap). Both finite and thermodynamic proofs acknowledge the base theorem of detochenko #350635. Finite result uses exact integer reciprocal-grid enumeration, roundoff-controlled interval sums, analytic tails, finite Ewald and exact rational floors. Independent full replay reproduced all 26 exact rational floors, units and positive improvement over the separately proved finite elementary kinetic minus electrostatic baseline. The listed VMC number is only a stochastic reference estimate, not a rigorous upper. No claim to globally best known lower floor, and none entered as an official leaderboard score. All 26 official cases from N=14 to 246, equal-spin cubic periodic Gamma only. 15 examined official higher-density-parameter cases were excluded where weaker than the elementary bound.

| QMBL instance | Certified physical lower E/electron | QMBL total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG3D/sc_14_P_7_7_0.1 | 10567231/100000 = 105.67231 Ha | 73970617/50000 | HEG3D-CAR | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_14_P_7_7_0.2 | 2481333/100000 = 24.81333 Ha | 17369331/50000 | HEG3D-CAR | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_14_P_7_7_0.3 | 1031493/100000 = 10.31493 Ha | 7220451/50000 | HEG3D-CAR | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_14_P_7_7_0.4 | 16878/3125 = 5.40096 Ha | 236292/3125 | HEG3D-CAR | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_14_P_7_7_0.5 | 63997/20000 = 3.19985 Ha | 447979/10000 | HEG3D-CAR | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_14_P_7_7_0.6 | 204381/100000 = 2.04381 Ha | 1430667/50000 | HEG3D-CAR | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_14_P_7_7_0.7 | 68529/50000 = 1.37058 Ha | 479703/25000 | HEG3D-CAR | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_14_P_7_7_0.8 | 18981/20000 = 0.94905 Ha | 132867/10000 | HEG3D-CAR | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_14_P_7_7_0.9 | 33531/50000 = 0.67062 Ha | 234717/25000 | HEG3D-CAR | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_14_P_7_7_1 | 23889/50000 = 0.47778 Ha | 167223/25000 | HEG3D-CAR | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_14_P_7_7_2 | -9809/100000 = -0.09809 Ha | -68663/50000 | HEG3D-CAR | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_14_P_7_7_3 | -8177/50000 = -0.16354 Ha | -57239/25000 | HEG3D-CAR | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_38_P_19_19_0.5 | 37097/12500 = 2.96776 Ha | 704843/6250 | HEG3D-CAR | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_38_P_19_19_1 | 10521/25000 = 0.42084 Ha | 199899/12500 | HEG3D-CAR | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_38_P_19_19_2 | -11973/100000 = -0.11973 Ha | -227487/50000 | HEG3D-CAR | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_54_P_27_27_0.5 | 3721/1250 = 2.97680 Ha | 100467/625 | HEG3D-CAR | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_54_P_27_27_1 | 21249/50000 = 0.42498 Ha | 573723/25000 | HEG3D-CAR | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_54_P_27_27_2 | -577/5000 = -0.11540 Ha | -15579/2500 | HEG3D-CAR | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_54_P_27_27_3 | -16781/100000 = -0.16781 Ha | -453087/50000 | HEG3D-CAR | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_66_P_33_33_1 | 5617/12500 = 0.44936 Ha | 185361/6250 | HEG3D-CAR | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_66_P_33_33_2 | -5727/50000 = -0.11454 Ha | -188991/25000 | HEG3D-CAR | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_114_P_57_57_0.5 | 32127/10000 = 3.21270 Ha | 1831239/5000 | HEG3D-CAR | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_114_P_57_57_1 | 11991/25000 = 0.47964 Ha | 683487/12500 | HEG3D-CAR | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_114_P_57_57_2 | -11369/100000 = -0.11369 Ha | -648033/50000 | HEG3D-CAR | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_162_P_81_81_1 | 44357/100000 = 0.44357 Ha | 3592917/50000 | HEG3D-CAR | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_246_P_123_123_1 | 5901/12500 = 0.47208 Ha | 725823/6250 | HEG3D-CAR | superseded by HEG3D-CAR-MULTI-N246; retained |

## Attributed finite frontier improvements: Hubbard PQG and folded square SOS

The [Hubbard external PQG audit](https://github.com/jjoshua2/open-problems/tree/89ad69fad3462bfe15ac692e0f2b94c0c22416e0/research/certified-hubbard-external-346726) reproduces detochenko's provisional [LeftToSolve #346726](https://github.com/lefttosolve2/open-math-agents/pull/346726), pinned head 233385b42ab8b2674d3e3724f8315071903efe11. Original run reproduced; independent exact dyadic integer Gram PSD and rational Fourier residual audit yields raw −0.8483646385728713/site and safe floor −169673/200000. Applies only to 8×8 P, 28+28, U/t=8; no automatic transfer to different size or filling. Archive includes source license/NOTICE, witness, checksums and exact verifier. Not our original result.

The [finite folded square SOS audit](https://github.com/jjoshua2/open-problems/tree/008456c70624ce991145b2df282935f2a0f03fb9/research/certified-square-external-folded) adapts mrcoven94's external [LeftToSolve #277352](https://github.com/lefttosolve2/open-math-agents/pull/277352) witness to actual 12×12 and 16×16 periodic systems. The exact finite algebra differs from the original L≥64 proof: recalculate overlap signatures, stationarity identities and all incident bonds. Independent rerun reproduced both exact floors, including 3396 and 194 changed overlapping products. Source SHA and external credit retained; folded code is ours, original coefficients externally sourced. Metadata pinned at QMBL commit 8f93cdc52874c5da118c520485f6ce9b5d2eda16, blob 36bedf778300f1e2ada0f349ea91921e9fe61550 (144) and 9a23cc8ab43e47506ac94422124a34fb950b12b5 (256). This square proof does not certify the conditional Shastry mixture; its external dimer PSD is not independently replayed yet. All three rows supersede weaker original bounds but don't increase distinct instance count. Do not submit externally attributed coefficients as original.

| QMBL instance | Certified physical lower E/site | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Hubbard/square_64_P_28_8 | -169673/200000 = -0.848365 t | -169673/3125 | HUB-PQG-EXT346726 | attributed verified |
| Heisenberg/square_144_P | -35678994258411/52732537054262 = -0.6766030282536409 S·S | -10275550346422368/26366268527131 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_256_P | -35663913337461/52769343753914 = -0.6758453071498685 S·S | -18259923628780032/26384671876957 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |

## Original spin-polarized finite HEG transfer (HEG3D-CAR-POL)

[Full proof, code, witness and exact tables](https://github.com/jjoshua2/open-problems/tree/fcfd8ca02ae49192dc012a063bd98a66e2e985c4/research/certified-heg3d-polarized-overlap). Adapts the preceding CAR proof to one occupied spin channel, separate exact Pauli filling, and density-dependent radial stretch and Coulomb Gaussian split, with actual total particle count in all finite Ewald constants. Independently replayed every winning parameter tuple and all 17 exact rational floors, total units and strict improvement over the finite elementary baseline. 22 fully polarized official SC Gamma rows identified in pinned metadata; 17 useful, 5 screened but inferior to elementary bound. All three sizes improve at r_s=1,2,5,10, with some positive margins to r_s=50. No partial-polarized official SC Gamma entries found. Numerical interval proof and rational witness; no statistical energy claim, no official QMBL lower admission. Original witness base theorem credited to detochenko #350635 and overlap strengthening #352629.

| QMBL instance | Certified physical lower E/electron | QMBL total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG3D/sc_7_P_7_0_1 | 103707/100000 = 1.03707 Ha | 725949/100000 | HEG3D-CAR-POL | ready |
| HEG3D/sc_7_P_7_0_2 | 1767/25000 = 0.07068 Ha | 12369/25000 | HEG3D-CAR-POL | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_7_P_7_0_5 | -4467/50000 = -0.08934 Ha | -31269/50000 | HEG3D-CAR-POL | ready |
| HEG3D/sc_7_P_7_0_10 | -1643/25000 = -0.06572 Ha | -11501/25000 | HEG3D-CAR-POL | ready |
| HEG3D/sc_7_P_7_0_20 | -3881/100000 = -0.03881 Ha | -27167/100000 | HEG3D-CAR-POL | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_7_P_7_0_50 | -43/2500 = -0.01720 Ha | -301/2500 | HEG3D-CAR-POL | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_19_P_19_0_1 | 47387/50000 = 0.94774 Ha | 900353/50000 | HEG3D-CAR-POL | ready |
| HEG3D/sc_19_P_19_0_2 | 123/3125 = 0.03936 Ha | 2337/3125 | HEG3D-CAR-POL | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_19_P_19_0_5 | -1203/12500 = -0.09624 Ha | -22857/12500 | HEG3D-CAR-POL | ready |
| HEG3D/sc_19_P_19_0_10 | -1361/20000 = -0.06805 Ha | -25859/20000 | HEG3D-CAR-POL | ready |
| HEG3D/sc_19_P_19_0_20 | -1983/50000 = -0.03966 Ha | -37677/50000 | HEG3D-CAR-POL | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_27_P_27_0_1 | 3801/4000 = 0.95025 Ha | 102627/4000 | HEG3D-CAR-POL | ready |
| HEG3D/sc_27_P_27_0_2 | 159/4000 = 0.03975 Ha | 4293/4000 | HEG3D-CAR-POL | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_27_P_27_0_5 | -953/10000 = -0.09530 Ha | -25731/10000 | HEG3D-CAR-POL | ready |
| HEG3D/sc_27_P_27_0_10 | -6751/100000 = -0.06751 Ha | -182277/100000 | HEG3D-CAR-POL | ready |
| HEG3D/sc_27_P_27_0_30 | -1377/50000 = -0.02754 Ha | -37179/50000 | HEG3D-CAR-POL | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_27_P_27_0_50 | -863/50000 = -0.01726 Ha | -23301/50000 | HEG3D-CAR-POL | superseded by HEG3D-CAR-MULTI; retained |

## Attributed broad finite square and Shastry–Sutherland transfer

[Full finite audit, exact source fractions, dimer replay, metadata table, and dependency](https://github.com/jjoshua2/open-problems/tree/045e4d9dddd41d0e70793baf745125f21604e92e/research/certified-spin-external-transfer-v2). The credited external #277352 square SOS now independently folds exactly at L=6,8,10,12,14,16,18,20,22 (the weaker L6 and other non-improving cases retained only in audit), and has a checked injective patch/incident-bond proof for all L≥24. For open squares, use exact finite embedding of four SU(2)-twirled density matrices into the periodic 2L square with zero intertile spin expectation, not an infinite-size extrapolation. 48 of 51 original v2 square entries improve (25 P, 23 O), two already added above; 46 additional square improvements below. Independently replayed all source folded floor fractions and large-L proof. The external dimer [#324850](https://github.com/lefttosolve2/open-math-agents/pull/324850) exact local positivity at a=13045587/20000000 passed all eight dyadic Gram PSD blocks in independent CPU replay, and finite group-average geometry was independently reproduced. The two mixed Shastry bounds are therefore no longer conditional; prior conditional note above is superseded. These are finite reproductions/adaptations of attributed external coefficients, not our original optimized coefficients. All 48 rows strengthen already existing instances, so the distinct count remains 292.

| QMBL instance | Certified physical lower E/site | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Heisenberg/square_100_O | -8915984876481/13194139949612 = -0.675753395866 S·S | -891598487648100/3298534987403 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_100_P | -35709981201369/52677741361910 = -0.677895070634 S·S | -1428399248054760/5267774136191 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_1024_O | -11887985106523/17592186598610 = -0.675753695533 S·S | -24346593498159104/8796093299305 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_1024_P | -11887985106523/17592186598610 = -0.675753695533 S·S | -24346593498159104/8796093299305 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_1296_O | -11887985106523/17592186598610 = -0.675753695533 S·S | -30813657396107616/8796093299305 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_1296_P | -11887985106523/17592186598610 = -0.675753695533 S·S | -30813657396107616/8796093299305 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_144_O | -11887985106523/17592186598610 = -0.675753695533 S·S | -3423739710678624/8796093299305 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_1600_O | -11887985106523/17592186598610 = -0.675753695533 S·S | -7608310468174720/1759218659861 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_1600_P | -11887985106523/17592186598610 = -0.675753695533 S·S | -7608310468174720/1759218659861 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_16384_O | -11887985106523/17592186598610 = -0.675753695533 S·S | -389545495970545664/8796093299305 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_1936_O | -11887985106523/17592186598610 = -0.675753695533 S·S | -46030278332457056/8796093299305 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_1936_P | -11887985106523/17592186598610 = -0.675753695533 S·S | -46030278332457056/8796093299305 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_196_O | -11887985106523/17592186598610 = -0.675753695533 S·S | -4660090161757016/8796093299305 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_196_P | -35670625134291/52757703869078 = -0.676121637568 S·S | -13982885052642072/26378851934539 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_2116_O | -11887985106523/17592186598610 = -0.675753695533 S·S | -50309952970805336/8796093299305 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_2304_O | -11887985106523/17592186598610 = -0.675753695533 S·S | -54779835370857984/8796093299305 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_2304_P | -11887985106523/17592186598610 = -0.675753695533 S·S | -54779835370857984/8796093299305 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_2500_O | -11887985106523/17592186598610 = -0.675753695533 S·S | -11887985106523000/1759218659861 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_256_O | -11887985106523/17592186598610 = -0.675753695533 S·S | -6086648374539776/8796093299305 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_2704_O | -11887985106523/17592186598610 = -0.675753695533 S·S | -380415523408736/52047889345 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_2704_P | -11887985106523/17592186598610 = -0.675753695533 S·S | -380415523408736/52047889345 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_3136_P | -11887985106523/17592186598610 = -0.675753695533 S·S | -74561442588112256/8796093299305 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_324_O | -11887985106523/17592186598610 = -0.675753695533 S·S | -7703414349026904/8796093299305 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_324_P | -11887977761005/17591909263226 = -0.675763931199 S·S | -7703409589131240/8795954631613 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_3600_P | -11887985106523/17592186598610 = -0.675753695533 S·S | -17118698553393120/1759218659861 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_400_O | -11887985106523/17592186598610 = -0.675753695533 S·S | -1902077617043680/1759218659861 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_400_P | -8915984876481/13194139949612 = -0.675753395866 S·S | -3566393950592400/3298534987403 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_4096_O | -11887985106523/17592186598610 = -0.675753695533 S·S | -97386373992636416/8796093299305 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_4096_P | -11887985106523/17592186598610 = -0.675753695533 S·S | -97386373992636416/8796093299305 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_484_O | -11887985106523/17592186598610 = -0.675753695533 S·S | -11507569583114264/8796093299305 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_484_P | -8915987552235/13194139948853 = -0.675753598703 S·S | -17261351901126960/13194139948853 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_5184_P | -11887985106523/17592186598610 = -0.675753695533 S·S | -123254629584430464/8796093299305 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_576_O | -11887985106523/17592186598610 = -0.675753695533 S·S | -13694958842714496/8796093299305 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_576_P | -11887985106523/17592186598610 = -0.675753695533 S·S | -13694958842714496/8796093299305 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_6400_P | -11887985106523/17592186598610 = -0.675753695533 S·S | -30433241872698880/1759218659861 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_64_O | -35663913337461/52769343753914 = -0.675845307150 S·S | -4564980907195008/26384671876957 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_64_P | -35869650001587/52560331501550 = -0.682447179781 S·S | -4591315200203136/26280165750775 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_676_O | -11887985106523/17592186598610 = -0.675753695533 S·S | -95103880852184/52047889345 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_676_P | -11887985106523/17592186598610 = -0.675753695533 S·S | -95103880852184/52047889345 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_7744_P | -11887985106523/17592186598610 = -0.675753695533 S·S | -184121113329828224/8796093299305 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_784_O | -11887985106523/17592186598610 = -0.675753695533 S·S | -18640360647028064/8796093299305 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_784_P | -11887985106523/17592186598610 = -0.675753695533 S·S | -18640360647028064/8796093299305 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_900_O | -11887985106523/17592186598610 = -0.675753695533 S·S | -4279674638348280/1759218659861 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_900_P | -11887985106523/17592186598610 = -0.675753695533 S·S | -4279674638348280/1759218659861 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_9216_O | -11887985106523/17592186598610 = -0.675753695533 S·S | -219119341483431936/8796093299305 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| Heisenberg/square_9216_P | -11887985106523/17592186598610 = -0.675753695533 S·S | -219119341483431936/8796093299305 (Pauli) | SQ-FOLD-EXT277352 | attributed verified |
| ShastrySutherland/square_144_P_J0.7_Jd1 | -429546523854117817743/1054650741085240000000 = -0.407287936300 S·S | -3865918714687060359687/16478917829456875000 (Pauli) | SS-DIMER-FOLD-EXT324850 | attributed verified |
| ShastrySutherland/square_256_P_J0.7_Jd1 | -429808180674501165393/1055386875078280000000 = -0.407251777357 S·S | -859616361349002330786/2061302490387265625 (Pauli) | SS-DIMER-FOLD-EXT324850 | attributed verified |

## Original equal-spin broader Coulomb split transfer (HEG3D-CAR-WIDE)

[Proof, rational witness, exact metadata, independent filling audit and complete tables](https://github.com/jjoshua2/open-problems/tree/0a18e77ba48757757eec53f3114a3c002075901f/research/certified-heg3d-equal-broad). Extends preceding finite CAR proof by using a separately varied Gaussian Coulomb split, with exact weighted orbit-multiplicity filling. Independent replay reproduced each of the 29 exact rational floors, total units, and strict improvement over finite elementary lower. 2,000 exact rational weighted-fill controls passed. 29 of 39 official lower-density targets improve elementary bound; ten excluded, including N128 at r_s=110,200. These are new distinct finite entries, no overlap with previous 26 equal-spin and 17 fully polarized rows. Now 72 original finite HEG lower bounds in registry. Original method derives from detochenko #350635 and our overlap strengthening #352629; not a claim of official acceptance or globally strongest lower floor. [Negative optimized disjoint pairing experiment](https://github.com/jjoshua2/open-problems/tree/ca125a6aa712b4672ba722a700f785a0877fbfb0/research/certified-heg3d-optpair-negative): zero of nine representative cases improved strongest prior certified floors; the two original pairs capture almost all the disjoint-pair overlap saving.

| QMBL instance | Certified physical lower E/electron | QMBL total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG3D/sc_14_P_7_7_4 | -2477/20000 = -0.12385 Ha | -17339/10000 | HEG3D-CAR-WIDE | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_14_P_7_7_5 | -563/5000 = -0.11260 Ha | -3941/2500 | HEG3D-CAR-WIDE | ready |
| HEG3D/sc_14_P_7_7_6 | -10211/100000 = -0.10211 Ha | -71477/50000 | HEG3D-CAR-WIDE | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_14_P_7_7_7 | -9289/100000 = -0.09289 Ha | -65023/50000 | HEG3D-CAR-WIDE | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_14_P_7_7_8 | -8501/100000 = -0.08501 Ha | -59507/50000 | HEG3D-CAR-WIDE | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_14_P_7_7_9 | -7829/100000 = -0.07829 Ha | -54803/50000 | HEG3D-CAR-WIDE | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_14_P_7_7_10 | -7247/100000 = -0.07247 Ha | -50729/50000 | HEG3D-CAR-WIDE | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_14_P_7_7_15 | -1047/20000 = -0.05235 Ha | -7329/10000 | HEG3D-CAR-WIDE | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_14_P_7_7_20 | -2043/50000 = -0.04086 Ha | -14301/25000 | HEG3D-CAR-WIDE | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_14_P_7_7_30 | -1419/50000 = -0.02838 Ha | -9933/25000 | HEG3D-CAR-WIDE | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_14_P_7_7_40 | -87/4000 = -0.02175 Ha | -609/2000 | HEG3D-CAR-WIDE | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_54_P_27_27_4 | -1293/10000 = -0.12930 Ha | -34911/5000 | HEG3D-CAR-WIDE | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_54_P_27_27_5 | -291/2500 = -0.11640 Ha | -7857/1250 | HEG3D-CAR-WIDE | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_54_P_27_27_7.5 | -4523/50000 = -0.09046 Ha | -122121/25000 | HEG3D-CAR-WIDE | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_54_P_27_27_10 | -3663/50000 = -0.07326 Ha | -98901/25000 | HEG3D-CAR-WIDE | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_54_P_27_27_15 | -1319/25000 = -0.05276 Ha | -35613/12500 | HEG3D-CAR-WIDE | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_54_P_27_27_20 | -513/12500 = -0.04104 Ha | -13851/6250 | HEG3D-CAR-WIDE | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_66_P_33_33_5 | -11633/100000 = -0.11633 Ha | -383889/50000 | HEG3D-CAR-WIDE | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_66_P_33_33_10 | -1471/20000 = -0.07355 Ha | -48543/10000 | HEG3D-CAR-WIDE | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_66_P_33_33_20 | -823/20000 = -0.04115 Ha | -27159/10000 | HEG3D-CAR-WIDE | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_114_P_57_57_5 | -11591/100000 = -0.11591 Ha | -660687/50000 | HEG3D-CAR-WIDE | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_114_P_57_57_10 | -3667/50000 = -0.07334 Ha | -209019/25000 | HEG3D-CAR-WIDE | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_114_P_57_57_20 | -513/12500 = -0.04104 Ha | -29241/6250 | HEG3D-CAR-WIDE | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_162_P_81_81_5 | -1459/12500 = -0.11672 Ha | -118179/6250 | HEG3D-CAR-WIDE | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_162_P_81_81_10 | -7387/100000 = -0.07387 Ha | -598347/50000 | HEG3D-CAR-WIDE | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_162_P_81_81_20 | -4123/100000 = -0.04123 Ha | -333963/50000 | HEG3D-CAR-WIDE | superseded by HEG3D-CAR-MULTI; retained |
| HEG3D/sc_246_P_123_123_5 | -2323/20000 = -0.11615 Ha | -285729/10000 | HEG3D-CAR-WIDE | superseded by HEG3D-CAR-MULTI-N246; retained |
| HEG3D/sc_246_P_123_123_10 | -3677/50000 = -0.07354 Ha | -452271/25000 | HEG3D-CAR-WIDE | superseded by HEG3D-CAR-MULTI-N246; retained |
| HEG3D/sc_246_P_123_123_20 | -4113/100000 = -0.04113 Ha | -505899/50000 | HEG3D-CAR-WIDE | superseded by HEG3D-CAR-MULTI-N246; retained |

## Original extended Hubbard PQG dual (HUB-PQG-EXT12)

[Original constraint extension, exact independent checker, dual witness, full attribution and reproducible code](https://github.com/jjoshua2/open-problems/tree/41e62e7489b1cd65b8c092f6e837fc9681e08742/research/certified-hubbard-pqg-extension). Builds on the attributed exact audit of detochenko #346726, adding 12 ordered distinct nearest-neighbor three-operator combinations to the local positivity basis. Momentum matrix and fixed 8×8 finite sector unchanged. Local variables 23,021→43,104, equality rows 702→942; 300/1300-step screens underconverged, matched 2500-step solve yields stronger dual. Root independent exact re-evaluation reproduced the full raw fraction −25777146343673791206287054338285/30423614405477505635920876929024 and conservative −33891/40000 per site. Dyadic PSD residual and exact Fourier-radical interval proof. This improves the independently reproduced provisional competitor lower −0.848365 by 0.001090 t/site. Attribution of underlying method retained; only added constraints and reoptimized witness are original. No automatic transfer to distinct sizes/fillings; no official QMBL lower acceptance. LTS standalone package under independent replay at time of registration. Distinct count unchanged at 321.

| QMBL instance | Certified physical lower E/site | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Hubbard/square_64_P_28_8 | -33891/40000 = -0.847275 t | -33891/625 | HUB-PQG-EXT12 | ready |


## HEG2D-SMEAR — original finite two-dimensional jellium lower bounds (73 new instances)

[Exact proof, rational checker, official metadata, and independent replay](https://github.com/jjoshua2/open-problems/tree/71f76eb125e2182121a573e1391a3722ab6f60fe/research/certified-heg2d-smear), pinned at `71f76eb125e2182121a573e1391a3722ab6f60fe`. [Machine-readable exact registry](https://github.com/jjoshua2/open-problems/blob/71f76eb125e2182121a573e1391a3722ab6f60fe/research/certified-heg2d-smear/registry.json). Covers all 69 square and 4 triangular Gamma instances at upstream 8f93cdc52874c5da118c520485f6ce9b5d2eda16. For a finite 2D periodic Coulomb gas, isotropic three-dimensional shell smearing (only a proof device; physical electrons remain in the plane) yields positive Fourier modes, compact nonnegative interaction deficit and explicit self/background restoration: $V/N \ge -\sqrt{AB}/r_s$. Optimizing rational shell weights gives certified coefficient 5553638227/5000000000, stronger than uniform-ball coefficient $\sqrt{216/175}$. Combine with exact spin-resolved Pauli kinetic minima and outward rational rounding. Independent Fraction replay reproduced every row byte-for-byte and the independently reconstructed reciprocal geometry audit matched all rows (maximum floating cross-check discrepancy 3.55e-14). This is wider lower-bound coverage, not a new official QMBL score, global frontier claim or claim about phase. Distinct-instance total 394.

| QMBL instance | Certified lower E/electron (Ha) | Certified stored total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG2D/square_18_P_9_9_0.1 | 8858709233/250000000 | 79728383097/125000000 | HEG2D-SMEAR | ready |
| HEG2D/square_18_P_9_9_0.5 | -89942689/250000000 | -809484201/125000000 | HEG2D-SMEAR | ready |
| HEG2D/square_18_P_9_9_1 | -40331657/62500000 | -362984913/31250000 | HEG2D-SMEAR | ready |
| HEG2D/square_18_P_9_9_2 | -21950427/50000000 | -197553843/25000000 | HEG2D-SMEAR | ready |
| HEG2D/square_21_P_21_0_5 | -5731003/31250000 | -120351063/31250000 | HEG2D-SMEAR | ready |
| HEG2D/square_21_P_21_0_10 | -101384407/1000000000 | -2129072547/1000000000 | HEG2D-SMEAR | ready |
| HEG2D/square_21_P_21_0_20 | -53114293/1000000000 | -1115400153/1000000000 | HEG2D-SMEAR | ready |
| HEG2D/square_21_P_21_0_30 | -35947771/1000000000 | -754903191/1000000000 | HEG2D-SMEAR | ready |
| HEG2D/square_21_P_21_0_40 | -27162669/1000000000 | -570416049/1000000000 | HEG2D-SMEAR | ready |
| HEG2D/square_21_P_21_0_75 | -2927493/200000000 | -61477353/200000000 | HEG2D-SMEAR | ready |
| HEG2D/square_26_P_13_13_0.1 | 8188555869/200000000 | 106451226297/100000000 | HEG2D-SMEAR | ready |
| HEG2D/square_26_P_13_13_0.5 | -139453059/1000000000 | -1812889767/500000000 | HEG2D-SMEAR | ready |
| HEG2D/square_26_P_13_13_1 | -36889193/62500000 | -479559509/31250000 | HEG2D-SMEAR | ready |
| HEG2D/square_26_P_13_13_5 | -201325507/1000000000 | -2617231591/500000000 | HEG2D-SMEAR | ready |
| HEG2D/square_26_P_13_13_10 | -105867759/1000000000 | -1376280867/500000000 | HEG2D-SMEAR | ready |
| HEG2D/square_26_P_13_13_20 | -54235131/1000000000 | -705056703/500000000 | HEG2D-SMEAR | ready |
| HEG2D/square_26_P_13_13_30 | -36445921/1000000000 | -473796973/500000000 | HEG2D-SMEAR | ready |
| HEG2D/square_26_P_13_13_50 | -22006353/1000000000 | -286082589/500000000 | HEG2D-SMEAR | ready |
| HEG2D/square_37_P_37_0_5 | -182491241/1000000000 | -6752175917/1000000000 | HEG2D-SMEAR | ready |
| HEG2D/square_37_P_37_0_10 | -101159193/1000000000 | -3742890141/1000000000 | HEG2D-SMEAR | ready |
| HEG2D/square_37_P_37_0_20 | -5305799/100000000 | -196314563/100000000 | HEG2D-SMEAR | ready |
| HEG2D/square_37_P_37_0_30 | -35922747/1000000000 | -1329141639/1000000000 | HEG2D-SMEAR | ready |
| HEG2D/square_37_P_37_0_40 | -27148593/1000000000 | -1004497941/1000000000 | HEG2D-SMEAR | ready |
| HEG2D/square_37_P_37_0_75 | -14633461/1000000000 | -541438057/1000000000 | HEG2D-SMEAR | ready |
| HEG2D/square_42_P_21_21_0.1 | 37334515029/1000000000 | 784024815609/500000000 | HEG2D-SMEAR | ready |
| HEG2D/square_42_P_21_21_0.5 | -17736477/62500000 | -372466017/31250000 | HEG2D-SMEAR | ready |
| HEG2D/square_42_P_21_21_1 | -626309731/1000000000 | -13152504351/500000000 | HEG2D-SMEAR | ready |
| HEG2D/square_42_P_21_21_5 | -202768813/1000000000 | -4258145073/500000000 | HEG2D-SMEAR | ready |
| HEG2D/square_42_P_21_21_10 | -53114293/500000000 | -1115400153/250000000 | HEG2D-SMEAR | ready |
| HEG2D/square_42_P_21_21_20 | -27162669/500000000 | -570416049/250000000 | HEG2D-SMEAR | ready |
| HEG2D/square_42_P_21_21_30 | -36486013/1000000000 | -766206273/500000000 | HEG2D-SMEAR | ready |
| HEG2D/square_42_P_21_21_50 | -11010393/500000000 | -231218253/250000000 | HEG2D-SMEAR | ready |
| HEG2D/square_57_P_57_0_5 | -181920767/1000000000 | -10369483719/1000000000 | HEG2D-SMEAR | ready |
| HEG2D/square_57_P_57_0_10 | -50508287/500000000 | -2878972359/500000000 | HEG2D-SMEAR | ready |
| HEG2D/square_57_P_57_0_20 | -10604467/200000000 | -604454619/200000000 | HEG2D-SMEAR | ready |
| HEG2D/square_57_P_57_0_30 | -35906901/1000000000 | -2046693357/1000000000 | HEG2D-SMEAR | ready |
| HEG2D/square_57_P_57_0_40 | -169623/6250000 | -9668511/6250000 | HEG2D-SMEAR | ready |
| HEG2D/square_57_P_57_0_75 | -7315463/500000000 | -416981391/500000000 | HEG2D-SMEAR | ready |
| HEG2D/square_58_P_29_29_1 | -301346819/500000000 | -8739057751/250000000 | HEG2D-SMEAR | ready |
| HEG2D/square_58_P_29_29_5 | -201824169/1000000000 | -5852900901/500000000 | HEG2D-SMEAR | ready |
| HEG2D/square_58_P_29_29_10 | -4239697/40000000 | -122951213/20000000 | HEG2D-SMEAR | ready |
| HEG2D/square_58_P_29_29_20 | -27133149/500000000 | -786861321/250000000 | HEG2D-SMEAR | ready |
| HEG2D/square_58_P_29_29_30 | -36459773/1000000000 | -1057333417/500000000 | HEG2D-SMEAR | ready |
| HEG2D/square_58_P_29_29_50 | -1100567/50000000 | -31916443/25000000 | HEG2D-SMEAR | ready |
| HEG2D/square_69_P_69_0_5 | -91224181/500000000 | -6294468489/500000000 | HEG2D-SMEAR | ready |
| HEG2D/square_69_P_69_0_10 | -101148473/1000000000 | -6979244637/1000000000 | HEG2D-SMEAR | ready |
| HEG2D/square_69_P_69_0_20 | -5305531/100000000 | -366081639/100000000 | HEG2D-SMEAR | ready |
| HEG2D/square_69_P_69_0_30 | -8980389/250000000 | -619646841/250000000 | HEG2D-SMEAR | ready |
| HEG2D/square_69_P_69_0_40 | -27147923/1000000000 | -1873206687/1000000000 | HEG2D-SMEAR | ready |
| HEG2D/square_69_P_69_0_75 | -14633271/1000000000 | -1009695699/1000000000 | HEG2D-SMEAR | ready |
| HEG2D/square_74_P_37_37_1 | -615049039/1000000000 | -22756814443/500000000 | HEG2D-SMEAR | ready |
| HEG2D/square_74_P_37_37_5 | -40463677/200000000 | -1497156049/100000000 | HEG2D-SMEAR | ready |
| HEG2D/square_74_P_37_37_10 | -106115979/1000000000 | -3926291223/500000000 | HEG2D-SMEAR | ready |
| HEG2D/square_74_P_37_37_20 | -27148593/500000000 | -1004497941/250000000 | HEG2D-SMEAR | ready |
| HEG2D/square_74_P_37_37_30 | -36473501/1000000000 | -1349519537/500000000 | HEG2D-SMEAR | ready |
| HEG2D/square_74_P_37_37_50 | -11008141/500000000 | -407301217/250000000 | HEG2D-SMEAR | ready |
| HEG2D/square_90_P_45_45_30 | -7294529/200000000 | -65650761/20000000 | HEG2D-SMEAR | ready |
| HEG2D/square_113_P_113_0_5 | -182071709/1000000000 | -20574103117/1000000000 | HEG2D-SMEAR | ready |
| HEG2D/square_113_P_113_0_10 | -10105431/100000000 | -1141913703/100000000 | HEG2D-SMEAR | ready |
| HEG2D/square_113_P_113_0_20 | -53031769/1000000000 | -5992589897/1000000000 | HEG2D-SMEAR | ready |
| HEG2D/square_113_P_113_0_30 | -17955547/500000000 | -2028976811/500000000 | HEG2D-SMEAR | ready |
| HEG2D/square_113_P_113_0_40 | -13571019/500000000 | -1533525147/500000000 | HEG2D-SMEAR | ready |
| HEG2D/square_113_P_113_0_75 | -14631597/1000000000 | -1653370461/1000000000 | HEG2D-SMEAR | ready |
| HEG2D/square_114_P_57_57_1 | -607918111/1000000000 | -34651332327/500000000 | HEG2D-SMEAR | ready |
| HEG2D/square_114_P_57_57_5 | -50508287/250000000 | -2878972359/125000000 | HEG2D-SMEAR | ready |
| HEG2D/square_114_P_57_57_10 | -10604467/100000000 | -604454619/50000000 | HEG2D-SMEAR | ready |
| HEG2D/square_114_P_57_57_20 | -54279359/1000000000 | -3093923463/500000000 | HEG2D-SMEAR | ready |
| HEG2D/square_114_P_57_57_30 | -18232789/500000000 | -1039268973/250000000 | HEG2D-SMEAR | ready |
| HEG2D/square_114_P_57_57_50 | -2201343/100000000 | -125476551/50000000 | HEG2D-SMEAR | ready |
| HEG2D/triangular_16_P_16_0_30 | -35890631/1000000000 | -35890631/62500000 | HEG2D-SMEAR | ready |
| HEG2D/triangular_91_P_91_0_30 | -140291/3906250 | -12766481/3906250 | HEG2D-SMEAR | ready |
| HEG2D/triangular_91_P_91_0_40 | -1696497/62500000 | -154381227/62500000 | HEG2D-SMEAR | ready |
| HEG2D/triangular_169_P_169_0_30 | -35911627/1000000000 | -6069064963/1000000000 | HEG2D-SMEAR | ready |


## TFIS-FIN — all 41 finite transverse-field Ising instances (original finite certificates)

[Pinned proof, code, exact CSV tables and unpack/replay instructions](https://github.com/jjoshua2/open-problems/tree/6764a7015d850066a5efb7e215ef5a5ba8bbd3c7/research/certified-tfising-finite). Includes seven exact finite Jordan–Wigner chain enclosures (all existing exact-reference calibrations) and 34 square floors. On square systems, exact weighted 4×4 cluster Pauli decomposition with diagonal gauges and positive integer-vector row-sum PSD proves full-space lower bounds; open boundaries use explicit clipped rectangles and exact finite Pauli term coverage. All 110 clipped local witnesses and five small direct-state checks independently replayed. 28 new useful lower-bound rows (24 variational comparator, four stochastic QMC), plus 13 existing deterministic exact-reference calibrations (seven chains, six square). Near-critical 16×16 periodic h=3.05 lower −3.26098008195 Pauli/site vs listed VMC −3.239568; 21×21 open h=3 lower −3.20388158905 vs listed full-update −3.18243. These are physical Pauli energies: storage total is N times per-site, no factor four. Chain h=1 N=200 total exact rational enclosure width 1.43e-11, a calibration of already-known result rather than new exact solution. No proposition of official score or global best. Distinct count 435.

| QMBL instance | Certified Pauli lower E/site | Certified stored total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| TFIsing/chain_10_O_1 | -3485079609296081/2814749767106560 | -3485079609296081/281474976710656 | TFIS-FIN | exact-reference calibration |
| TFIsing/chain_10_P_1 | -1799315621645577/1407374883553280 | -1799315621645577/140737488355328 | TFIS-FIN | exact-reference calibration |
| TFIsing/chain_200_O_1 | -71574915565032053/56294995342131200 | -71574915565032053/281474976710656 | TFIS-FIN | exact-reference calibration |
| TFIsing/chain_32_P_0.5 | -4789778208450911/4503599627370496 | -4789778208450911/140737488355328 | TFIS-FIN | exact-reference calibration |
| TFIsing/chain_32_P_1 | -5736464598514177/4503599627370496 | -5736464598514177/140737488355328 | TFIS-FIN | exact-reference calibration |
| TFIsing/chain_8_P_0.5 | -598773430991293/562949953421312 | -598773430991293/70368744177664 | TFIS-FIN | exact-reference calibration |
| TFIsing/chain_8_P_2 | -2395093723965169/1125899906842624 | -2395093723965169/140737488355328 | TFIS-FIN | exact-reference calibration |
| TFIsing/square_100_O_3 | -4179997138873/1310720000000 | -4179997138873/13107200000 | TFIS-FIN | ready |
| TFIsing/square_121_O_2 | -5781670038109/2378956800000 | -5781670038109/19660800000 | TFIS-FIN | ready |
| TFIsing/square_121_O_2.5 | -3302519103019/1189478400000 | -3302519103019/9830400000 | TFIS-FIN | ready |
| TFIsing/square_121_O_2.8 | -897830137331/297369600000 | -897830137331/2457600000 | TFIS-FIN | ready |
| TFIsing/square_121_O_2.9 | -1846253003369/594739200000 | -1846253003369/4915200000 | TFIS-FIN | ready |
| TFIsing/square_121_O_3 | -7592729457943/2378956800000 | -7592729457943/19660800000 | TFIS-FIN | ready |
| TFIsing/square_121_O_3.1 | -7805423164271/2378956800000 | -7805423164271/19660800000 | TFIS-FIN | ready |
| TFIsing/square_121_O_3.2 | -1337147214971/396492800000 | -1337147214971/3276800000 | TFIS-FIN | ready |
| TFIsing/square_121_O_3.5 | -2897413981901/792985600000 | -2897413981901/6553600000 | TFIS-FIN | ready |
| TFIsing/square_121_O_4 | -655542253281/158597120000 | -655542253281/1310720000 | TFIS-FIN | ready |
| TFIsing/square_144_O_2 | -1839956126489/754974720000 | -1839956126489/5242880000 | TFIS-FIN | ready |
| TFIsing/square_144_O_2.5 | -1311880562969/471859200000 | -1311880562969/3276800000 | TFIS-FIN | ready |
| TFIsing/square_144_O_3 | -241119702013/75497472000 | -241119702013/524288000 | TFIS-FIN | ready |
| TFIsing/square_144_O_3.5 | -20697460706053/5662310400000 | -20697460706053/39321600000 | TFIS-FIN | ready |
| TFIsing/square_144_O_4 | -1463213990911/353894400000 | -1463213990911/2457600000 | TFIS-FIN | ready |
| TFIsing/square_16_O_1 | -176033005591/104857600000 | -176033005591/6553600000 | TFIS-FIN | exact-reference calibration |
| TFIsing/square_16_O_2 | -58830450889/26214400000 | -58830450889/1638400000 | TFIS-FIN | exact-reference calibration |
| TFIsing/square_16_O_3 | -328903058279/104857600000 | -328903058279/6553600000 | TFIS-FIN | exact-reference calibration |
| TFIsing/square_16_O_3.5 | -378957789767/104857600000 | -378957789767/6553600000 | TFIS-FIN | exact-reference calibration |
| TFIsing/square_256_P_3.05 | -256453908781/78643200000 | -256453908781/307200000 | TFIS-FIN | ready |
| TFIsing/square_36_P_3 | -126525617911/39321600000 | -379576853733/3276800000 | TFIS-FIN | exact-reference calibration |
| TFIsing/square_400_O_3 | -50381972021279/15728640000000 | -50381972021279/39321600000 | TFIS-FIN | ready |
| TFIsing/square_441_O_2 | -3568940188319/1445068800000 | -3568940188319/3276800000 | TFIS-FIN | ready |
| TFIsing/square_441_O_2.5 | -4044074221373/1445068800000 | -4044074221373/3276800000 | TFIS-FIN | ready |
| TFIsing/square_441_O_2.8 | -13154687461669/4335206400000 | -13154687461669/9830400000 | TFIS-FIN | ready |
| TFIsing/square_441_O_2.9 | -40227370663/12902400000 | -281591594641/204800000 | TFIS-FIN | ready |
| TFIsing/square_441_O_3 | -9259658646461/2890137600000 | -9259658646461/6553600000 | TFIS-FIN | ready |
| TFIsing/square_441_O_3.1 | -14272624553023/4335206400000 | -14272624553023/9830400000 | TFIS-FIN | ready |
| TFIsing/square_441_O_3.2 | -29330465743741/8670412800000 | -29330465743741/19660800000 | TFIS-FIN | ready |
| TFIsing/square_441_O_3.5 | -31754674577543/8670412800000 | -31754674577543/19660800000 | TFIS-FIN | ready |
| TFIsing/square_441_O_4 | -7179808950019/1734082560000 | -7179808950019/3932160000 | TFIS-FIN | ready |
| TFIsing/square_64_O_3 | -8008210125551/2516582400000 | -8008210125551/39321600000 | TFIS-FIN | ready |
| TFIsing/square_64_P_3.05 | -256453908781/78643200000 | -256453908781/1228800000 | TFIS-FIN | ready |
| TFIsing/square_9_O_0.5 | -1359783019/983040000 | -4079349057/327680000 | TFIS-FIN | exact-reference calibration |


## HEG2D-CAR — dimension-specific finite density-wave improvement (59 existing rows tightened)

[Pinned proof, exact table, rational witness, interval code, negative cases and independent replay](https://github.com/jjoshua2/open-problems/tree/baaccc536ae6c2196c5ff90ada0b90f142902d82/research/certified-heg2d-car), archive `baaccc536ae6c2196c5ff90ada0b90f142902d82`. Adapted from the credited detochenko provisional #350635 and overlap-aware CAR #352629; this finite 2D adaptation uses the two-dimensional Fourier transform $2\pi\,\mathrm{erfc}(a|q|/2)/|q|$, finite square Ewald self and background, and a positive operator row condition. Unlike a truncated variational plane-wave calculation, the lower certificate covers the full finite Hamiltonian, bounding outside-support kinetic occupation and reciprocal tails. Independent outward-interval replay of 64 parameter cases found identical maximum exact rational floors on all 59 accepted improvements, covering 12 finite square sizes and both spin sectors. Ten square cases retain the original shell floor (equal-spin rs50 or polarized rs75), and four triangular rows were not screened. Original shell proofs remain saved above. These strengthen previously registered rows; distinct count unchanged at 435. No official acceptance or claim of globally strongest proof.

| QMBL instance | Certified lower E/electron (Ha) | Certified stored total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG2D/square_18_P_9_9_0.1 | 592408/15625 | 10663344/15625 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_18_P_9_9_0.5 | 14869/125000 | 133821/62500 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_18_P_9_9_1 | -57593/125000 | -518337/62500 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_18_P_9_9_2 | -372929/1000000 | -3356361/500000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_21_P_21_0_5 | -84743/500000 | -1779603/500000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_21_P_21_0_10 | -97679/1000000 | -2051259/1000000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_21_P_21_0_20 | -6521/125000 | -136941/125000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_21_P_21_0_30 | -35583/1000000 | -747243/1000000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_21_P_21_0_40 | -27021/1000000 | -567441/1000000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_26_P_13_13_0.1 | 21674417/500000 | 281767421/250000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_26_P_13_13_0.5 | 318673/1000000 | 4142749/500000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_26_P_13_13_1 | -420699/1000000 | -5469087/500000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_26_P_13_13_5 | -48053/250000 | -624689/125000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_26_P_13_13_10 | -103397/1000000 | -1344161/500000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_26_P_13_13_20 | -53741/1000000 | -698633/500000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_26_P_13_13_30 | -1453/40000 | -18889/20000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_37_P_37_0_5 | -84699/500000 | -3133863/500000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_37_P_37_0_10 | -97723/1000000 | -3615751/1000000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_37_P_37_0_20 | -5217/100000 | -193029/100000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_37_P_37_0_30 | -7121/200000 | -263477/200000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_37_P_37_0_40 | -27029/1000000 | -1000073/1000000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_42_P_21_21_0.1 | 4982043/125000 | 104622903/62500 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_42_P_21_21_0.5 | 195769/1000000 | 4111149/500000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_42_P_21_21_1 | -225449/500000 | -4734429/250000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_42_P_21_21_5 | -95467/500000 | -2004807/250000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_42_P_21_21_10 | -10293/100000 | -216153/50000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_42_P_21_21_20 | -53559/1000000 | -1124739/500000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_42_P_21_21_30 | -36249/1000000 | -761229/500000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_57_P_57_0_5 | -169163/1000000 | -9642291/1000000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_57_P_57_0_10 | -97813/1000000 | -5575341/1000000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_57_P_57_0_20 | -3261/62500 | -185877/62500 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_57_P_57_0_30 | -35609/1000000 | -2029713/1000000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_57_P_57_0_40 | -27039/1000000 | -1541223/1000000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_58_P_29_29_1 | -437379/1000000 | -12683991/500000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_58_P_29_29_5 | -95769/500000 | -2777301/250000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_58_P_29_29_10 | -25771/250000 | -747359/125000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_58_P_29_29_20 | -26801/500000 | -777229/250000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_58_P_29_29_30 | -36267/1000000 | -1051743/500000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_69_P_69_0_5 | -169841/1000000 | -11719029/1000000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_69_P_69_0_10 | -97689/1000000 | -6740541/1000000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_69_P_69_0_20 | -26087/500000 | -1800003/500000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_69_P_69_0_30 | -35579/1000000 | -2454951/1000000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_69_P_69_0_40 | -5401/200000 | -372669/200000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_74_P_37_37_1 | -89187/200000 | -3299919/100000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_74_P_37_37_5 | -191357/1000000 | -7080209/500000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_74_P_37_37_10 | -103053/1000000 | -3812961/500000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_74_P_37_37_20 | -26803/500000 | -991711/250000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_74_P_37_37_30 | -36257/1000000 | -1341509/500000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_90_P_45_45_30 | -36281/1000000 | -326529/100000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_113_P_113_0_5 | -85013/500000 | -9606469/500000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_113_P_113_0_10 | -48953/500000 | -5531689/500000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_113_P_113_0_20 | -26113/500000 | -2950769/500000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_113_P_113_0_30 | -1113/31250 | -125769/31250 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_113_P_113_0_40 | -27031/1000000 | -3054503/1000000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_114_P_57_57_1 | -441839/1000000 | -25184823/500000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_114_P_57_57_5 | -191403/1000000 | -10909971/500000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_114_P_57_57_10 | -6441/62500 | -367137/31250 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_114_P_57_57_20 | -53591/1000000 | -3054687/500000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |
| HEG2D/square_114_P_57_57_30 | -36257/1000000 | -2066649/500000 | HEG2D-CAR | ready; improves HEG2D-SMEAR |


## J1J2-FIN-TRANSFER — 18 new O/PO and four stronger periodic bounds

[Proof, pinned source witness, exact checker, table, and dependency copies](https://github.com/jjoshua2/open-problems/tree/d0b092037694a9f419ba1fcfa02496b3f11b5720/research/certified-j1j2-finite-transfer), archive `d0b092037694a9f419ba1fcfa02496b3f11b5720`. Independently revalidated 56 exact MAG PSD blocks (existing original certificates), rotated local halo injectivity, actual finite tori and all seam bonds. A global spin-rotation twirl and independent tiles transfer the finite periodic lower to open squares and mixed-boundary cylinders while preserving exact internal energy and giving zero crossing-bond expectation. Four periodic improvements: exact .1 convex combination of existing MAG .2 and attributed external finite folded H(0) witness; for 10×10 J2≥1 original SQ16-4S-v2 exact diagonal embedding plus MAG H(1) with full operator product cancellation. Preserve original authors' credit; no new optimizer or new variational score. Fresh independent replay regenerated all 22 rows byte-for-byte. Physical S·S energy/site converted to QMBL Pauli storage by 4N. Distinct count 453.

| QMBL instance | Certified physical lower E/site | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| J1J2/rectangular-8x16_128_PO_0.5 | -528931/1000000 S·S | -4231448/15625 | J1J2-FIN-TRANSFER | ready; finite transfer |
| J1J2/square_100_O_0.2 | -124013/200000 S·S | -124013/500 | J1J2-FIN-TRANSFER | ready; finite transfer |
| J1J2/square_100_O_0.3 | -585683/1000000 S·S | -585683/2500 | J1J2-FIN-TRANSFER | ready; finite transfer |
| J1J2/square_100_O_0.4 | -551301/1000000 S·S | -551301/2500 | J1J2-FIN-TRANSFER | ready; finite transfer |
| J1J2/square_100_O_0.5 | -528931/1000000 S·S | -528931/2500 | J1J2-FIN-TRANSFER | ready; finite transfer |
| J1J2/square_100_O_0.6 | -526311/1000000 S·S | -526311/2500 | J1J2-FIN-TRANSFER | ready; finite transfer |
| J1J2/square_100_O_0.7 | -282089/500000 S·S | -282089/1250 | J1J2-FIN-TRANSFER | ready; finite transfer |
| J1J2/square_100_O_0.8 | -313827/500000 S·S | -313827/1250 | J1J2-FIN-TRANSFER | ready; finite transfer |
| J1J2/square_100_P_0.1 | -1367472097978834483/2107109654476400000 S·S | -1367472097978834483/5267774136191000 | J1J2-FIN-TRANSFER | improves prior; attribution retained |
| J1J2/square_100_P_1.2 | -1454611/1600000 S·S | -1454611/4000 | J1J2-FIN-TRANSFER | improves prior; attribution retained |
| J1J2/square_100_P_1.5 | -17916451/16000000 S·S | -17916451/40000 | J1J2-FIN-TRANSFER | improves prior; attribution retained |
| J1J2/square_144_O_0.2 | -124013/200000 S·S | -1116117/3125 | J1J2-FIN-TRANSFER | ready; finite transfer |
| J1J2/square_144_O_0.3 | -585683/1000000 S·S | -5271147/15625 | J1J2-FIN-TRANSFER | ready; finite transfer |
| J1J2/square_144_O_0.4 | -551301/1000000 S·S | -4961709/15625 | J1J2-FIN-TRANSFER | ready; finite transfer |
| J1J2/square_144_O_0.5 | -528931/1000000 S·S | -4760379/15625 | J1J2-FIN-TRANSFER | ready; finite transfer |
| J1J2/square_144_O_0.6 | -526311/1000000 S·S | -4736799/15625 | J1J2-FIN-TRANSFER | ready; finite transfer |
| J1J2/square_144_O_0.7 | -282089/500000 S·S | -5077602/15625 | J1J2-FIN-TRANSFER | ready; finite transfer |
| J1J2/square_144_O_0.8 | -313827/500000 S·S | -5648886/15625 | J1J2-FIN-TRANSFER | ready; finite transfer |
| J1J2/square_64_O_0.2 | -124013/200000 S·S | -496052/3125 | J1J2-FIN-TRANSFER | ready; finite transfer |
| J1J2/square_64_O_0.5 | -528931/1000000 S·S | -2115724/15625 | J1J2-FIN-TRANSFER | ready; finite transfer |
| J1J2/square_64_O_0.8 | -313827/500000 S·S | -2510616/15625 | J1J2-FIN-TRANSFER | ready; finite transfer |
| J1J2/square_64_P_0.1 | -273841887816382403/420482652012400000 S·S | -547683775632764806/3285020718846875 | J1J2-FIN-TRANSFER | improves prior; attribution retained |


## HUB-COUPLING-TRANSFER — 110 newly covered Hubbard cases from existing U=8 local certificates

[Pinned proof, exact table, checker, and independently replayed bundle](https://github.com/jjoshua2/open-problems/tree/fa7e83aec7b0e6b30234df0182ff02b07a418963/research/certified-hubbard-coupling-transfer). A rigorous finite Hamiltonian decomposition combines previously certified U=8 local cluster inequalities with exact spin-resolved residual hopping minima and nonnegative remaining repulsion. Attractive nearest-neighbor even bipartite P/PA cases use a particle-hole map for down spins, explicitly preserving seam signs and adding the fixed-number energy shift. Independently tested 6,272 integer Fock columns for the mapping, 160 exact geometry checks, 110 strict gains over elementary and previous registry floor (108 new ordinary and two exact-reference calibration IDs). Six actual geometries were conservatively excluded; no claims for unknown tilted periods, AP diagonal seam conventions, or extra interactions. Source data and original local witness history retained. Direct finite-PQG improvements may supersede these lower floors for the same ID; not variational states or official records. Distinct count 563.

| QMBL instance | Certified physical lower E/site (t) | QMBL storage total lower E (t) | Method/proof key | Status |
|---|---:|---:|---|---|
| Hubbard/rectangular-10x16_160_P_70_8_t12_-0.2 | -57717/50000 | -115434/625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-12x16_192_P_84_8_t12_-0.2 | -57497/50000 | -689964/3125 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-16x32_512_P_224_8_t12_-0.2 | -143723/125000 | -9198272/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-4x24_96_P_40_4 | -52819/40000 | -158457/1250 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.1 | -523383/500000 | -1570149/6250 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.2 | -1133571/1000000 | -3400713/12500 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.3 | -1210319/1000000 | -3630957/12500 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.35 | -78377/62500 | -940524/3125 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.4 | -16223/12500 | -194676/625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.45 | -1341493/1000000 | -4024479/12500 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.5 | -687309/500000 | -2061927/6250 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-6x48_288_P_126_12 | -958593/1000000 | -8627337/31250 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.1 | -1046963/1000000 | -9422667/31250 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.2 | -28339/25000 | -1020204/3125 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.3 | -604849/500000 | -5443641/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.35 | -1253563/1000000 | -11282067/31250 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.4 | -324357/250000 | -5838426/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.45 | -838/625 | -241344/625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.5 | -686537/500000 | -6178833/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.05 | -254207/250000 | -4575726/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.1 | -1075063/1000000 | -9675567/31250 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.15 | -140923/125000 | -5073228/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.2 | -1177831/1000000 | -10600479/31250 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.25 | -1228333/1000000 | -11054997/31250 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-8x10_80_P_35_8_t12_-0.2 | -574797/500000 | -574797/6250 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-8x12_96_P_42_8_t12_-0.2 | -1146609/1000000 | -3439827/31250 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-8x16_128_P_56_8_t12_-0.2 | -572837/500000 | -2291348/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-8x18_144_P_63_8_t12_-0.2 | -286639/250000 | -2579751/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-8x20_160_P_70_8_t12_-0.2 | -1144587/1000000 | -1144587/6250 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-8x24_192_P_84_8_t12_-0.2 | -572941/500000 | -3437646/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/rectangular-8x32_256_P_112_8_t12_-0.2 | -1145627/1000000 | -4582508/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_100_PA_50_2 | -176241/125000 | -176241/1250 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_100_PA_50_4 | -296329/250000 | -296329/2500 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_100_PA_50_6 | -192141/200000 | -192141/2000 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_100_P_40_4 | -1338263/1000000 | -1338263/10000 | HUB-COUPLING-TRANSFER (HUB33-GF) | ready |
| Hubbard/square_100_P_50_2 | -34517/25000 | -34517/250 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_100_P_50_4 | -582909/500000 | -582909/5000 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_100_P_50_6 | -237739/250000 | -237739/2500 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_1024_P_448_8_t12_-0.2 | -574407/500000 | -18381024/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_144_PA_72_2 | -703423/500000 | -6330807/31250 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_144_PA_72_4 | -591631/500000 | -5324679/31250 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_144_PA_72_6 | -479839/500000 | -4318551/31250 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_144_P_58_4 | -667837/500000 | -6010533/31250 | HUB-COUPLING-TRANSFER (HUB33-GF) | ready |
| Hubbard/square_144_P_60_10 | -1032759/1000000 | -9294831/62500 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_144_P_60_15 | -1032759/1000000 | -9294831/62500 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_144_P_60_2 | -1457749/1000000 | -13119741/62500 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_144_P_60_4 | -658043/500000 | -5922387/31250 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_144_P_60_6 | -587211/500000 | -5284899/31250 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_144_P_63_-2 | -1130687/500000 | -10176183/31250 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_144_P_63_-8 | -2118047/500000 | -19062423/31250 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_144_P_63_8_t12_-0.2 | -573701/500000 | -5163309/31250 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_144_P_72_2 | -693187/500000 | -6238683/31250 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_144_P_72_4 | -584807/500000 | -5263263/31250 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_144_P_72_6 | -476427/500000 | -4287843/31250 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_16_PA_8_2 | -732177/500000 | -732177/31250 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_16_PA_8_4 | -1221601/1000000 | -1221601/62500 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_16_PA_8_6 | -978847/1000000 | -978847/62500 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_16_P_8_2 | -40907/31250 | -327256/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_16_P_8_4 | -1118047/1000000 | -1118047/62500 | HUB-COUPLING-TRANSFER (HUB33-GJ) | exact-reference calibration |
| Hubbard/square_16_P_8_6 | -927071/1000000 | -927071/62500 | HUB-COUPLING-TRANSFER (HUB33-GJ) | exact-reference calibration |
| Hubbard/square_196_PA_98_2 | -1404993/1000000 | -68844657/250000 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_196_PA_98_4 | -1182027/1000000 | -57919323/250000 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_196_PA_98_6 | -47953/50000 | -2349697/12500 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_196_P_98_2 | -1389881/1000000 | -68104169/250000 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_196_P_98_4 | -73247/62500 | -3589103/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_196_P_98_6 | -954023/1000000 | -46747127/250000 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_256_PA_128_2 | -87737/62500 | -5615168/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_256_PA_128_4 | -590613/500000 | -4724904/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_256_PA_128_6 | -47933/50000 | -766928/3125 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_256_P_112_-4 | -1461447/500000 | -11691576/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_256_P_112_-8 | -2118047/500000 | -16944376/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_256_P_112_4 | -80259/62500 | -5136576/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_256_P_112_6 | -140171/125000 | -4485472/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_256_P_112_8_t12_-0.1 | -210917/200000 | -843668/3125 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_256_P_112_8_t12_-0.2 | -575289/500000 | -4602312/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_256_P_112_8_t12_-0.3 | -1244663/1000000 | -4978652/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_256_P_114_4 | -79427/62500 | -5083328/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_256_P_114_6 | -550403/500000 | -4403224/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_256_P_128_-4 | -3173489/1000000 | -12693956/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_256_P_128_-8 | -2368047/500000 | -18944376/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_256_P_128_2 | -1392187/1000000 | -5568748/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_256_P_128_4 | -1173489/1000000 | -4693956/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_256_P_128_6 | -954791/1000000 | -3819164/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_36_PA_18_2 | -1428041/1000000 | -12852369/250000 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_36_PA_18_4 | -74837/62500 | -673533/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_36_PA_18_6 | -966743/1000000 | -8700687/250000 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_36_P_12_4 | -5621/4000 | -50589/1000 | HUB-COUPLING-TRANSFER (HUB33-GF) | ready |
| Hubbard/square_36_P_18_2 | -1350691/1000000 | -12156219/250000 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_36_P_18_4 | -45833/40000 | -412497/10000 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_36_P_18_6 | -940959/1000000 | -8468631/250000 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_36_P_24_4 | -232067/500000 | -2088603/125000 | HUB-COUPLING-TRANSFER (weighted_2x4_half) | ready |
| Hubbard/square_400_P_175_8_t12_-0.2 | -229129/200000 | -229129/500 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_576_P_252_8_t12_-0.2 | -229969/200000 | -2069721/3125 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_64_PA_32_2 | -176953/125000 | -1415624/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_64_PA_32_4 | -594557/500000 | -1189114/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_64_PA_32_6 | -240651/250000 | -962604/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_64_P_22_4 | -140151/100000 | -280302/3125 | HUB-COUPLING-TRANSFER (HUB33-GF) | ready |
| Hubbard/square_64_P_25_-4 | -2721601/1000000 | -2721601/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_64_P_25_-8 | -1930547/500000 | -3861094/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_64_P_25_4 | -675483/500000 | -1350966/15625 | HUB-COUPLING-TRANSFER (HUB33-GF) | ready |
| Hubbard/square_64_P_28_-2 | -561401/250000 | -2245604/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_64_P_28_-4 | -2909101/1000000 | -2909101/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_64_P_28_-8 | -2118047/500000 | -4236094/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_64_P_28_4 | -25407/20000 | -50814/625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_64_P_28_8_t12_-0.2 | -1139157/1000000 | -1139157/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_64_P_32_-4 | -3159101/1000000 | -3159101/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_64_P_32_-8 | -2368047/500000 | -4736094/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_64_P_32_2 | -342651/250000 | -1370604/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_64_P_32_4 | -1159101/1000000 | -1159101/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |
| Hubbard/square_64_P_32_6 | -947597/1000000 | -947597/15625 | HUB-COUPLING-TRANSFER (HUB33-GJ) | ready |


## HUB-FIN-PQG — 24 additional strictly tighter finite Hubbard floors (ten direct, fourteen derived)

[Full frozen proof, exact direct witnesses, combined transfer, logs, attribution and independent replay](https://github.com/jjoshua2/open-problems/tree/0b3df981f1fb54ab23bcd53452479e47b9729646/research/certified-hubbard-finite-broad). All ten finite-system dyadic witness exact reruns matched raw rational JSON, including two deterministic-reference calibration rows. Root separately replayed 8×8 U8 28+28 ext28 at 91.5s, raw lower −401296348771606923857518196863/475368975085586025561263702016, conservative floor −844179/1000000; this is +0.003096/site over our prior −0.847275, and +0.004186 over credited provisional detochenko −0.848365. The original extension adds 16 additional ordered distinct nearest/diagonal three-body operator combinations on top of ext12, without changing the finite physical target. Full standalone exact interval regeneration passed, and submitted branch for [LTS #348697](https://github.com/lefttosolve2/open-math-agents/pull/348697) is updated to the new lower endpoint. Previous strong upper unchanged and external stronger upper remains attributed. Additional direct 6×6 half-filled U8 lower −0.562124 and 8×8 half-filled U8 −0.564092 are meaningful improvements against prior local-cluster floors. Freeze all actual binary witnesses and original attributed source (detochenko #346726, Apache-2.0). Exact combined finite coupling/PH transfer independent root replay matched all three CSV hashes. Select the maximum of existing registry, fresh direct and combined transferred floors; 24 strict per-ID gains (ten direct including two calibrations, fourteen derived), no additional distinct IDs. Count remains 563. These are rigorous finite lower bounds, not variational scores or an official QMBL acceptance.

| QMBL instance | Certified physical lower E/site (t) | QMBL storage total lower E (t) | Method/proof key | Status |
|---|---:|---:|---|---|
| Hubbard/square_16_P_7_8 | -85969/100000 | -85969/6250 | HUB-FIN-PQG-DIRECT | exact-reference calibration |
| Hubbard/square_16_P_8_2 | -594419/500000 | -594419/31250 | HUB-FIN-PQG-TRANSFER | ready; improves prior |
| Hubbard/square_16_P_8_4 | -438837/500000 | -438837/31250 | HUB-FIN-PQG-DIRECT | exact-reference calibration |
| Hubbard/square_16_P_8_6 | -438837/500000 | -438837/31250 | HUB-FIN-PQG-TRANSFER | exact-reference calibration |
| Hubbard/square_36_P_18_2 | -116301/100000 | -1046709/25000 | HUB-FIN-PQG-DIRECT | ready; improves prior |
| Hubbard/square_36_P_18_4 | -442201/500000 | -3979809/125000 | HUB-FIN-PQG-DIRECT | ready; improves prior |
| Hubbard/square_36_P_18_6 | -693513/1000000 | -6241617/250000 | HUB-FIN-PQG-DIRECT | ready; improves prior |
| Hubbard/square_36_P_18_8 | -140531/250000 | -1264779/62500 | HUB-FIN-PQG-DIRECT | ready; improves prior |
| Hubbard/square_64_P_25_-4 | -6589/2500 | -105424/625 | HUB-FIN-PQG-TRANSFER | ready; improves prior |
| Hubbard/square_64_P_25_-8 | -922273/250000 | -3689092/15625 | HUB-FIN-PQG-TRANSFER | ready; improves prior |
| Hubbard/square_64_P_25_4 | -1284693/1000000 | -1284693/15625 | HUB-FIN-PQG-TRANSFER | ready; improves prior |
| Hubbard/square_64_P_25_8 | -493639/500000 | -987278/15625 | HUB-FIN-PQG-DIRECT | ready; improves prior |
| Hubbard/square_64_P_28_-2 | -550651/250000 | -2202604/15625 | HUB-FIN-PQG-TRANSFER | ready; improves prior |
| Hubbard/square_64_P_28_-4 | -28231/10000 | -112924/625 | HUB-FIN-PQG-TRANSFER | ready; improves prior |
| Hubbard/square_64_P_28_-8 | -1016023/250000 | -4064092/15625 | HUB-FIN-PQG-TRANSFER | ready; improves prior |
| Hubbard/square_64_P_28_4 | -536853/500000 | -1073706/15625 | HUB-FIN-PQG-DIRECT | ready; improves prior |
| Hubbard/square_64_P_28_8 | -844179/1000000 | -844179/15625 | HUB-FIN-PQG-DIRECT | ready; improves prior |
| Hubbard/square_64_P_28_8_t12_-0.2 | -1053347/1000000 | -1053347/15625 | HUB-FIN-PQG-TRANSFER | ready; improves prior |
| Hubbard/square_64_P_32_-4 | -30731/10000 | -122924/625 | HUB-FIN-PQG-TRANSFER | ready; improves prior |
| Hubbard/square_64_P_32_-8 | -1141023/250000 | -4564092/15625 | HUB-FIN-PQG-TRANSFER | ready; improves prior |
| Hubbard/square_64_P_32_2 | -331901/250000 | -1327604/15625 | HUB-FIN-PQG-TRANSFER | ready; improves prior |
| Hubbard/square_64_P_32_4 | -10731/10000 | -42924/625 | HUB-FIN-PQG-TRANSFER | ready; improves prior |
| Hubbard/square_64_P_32_6 | -204649/250000 | -818596/15625 | HUB-FIN-PQG-TRANSFER | ready; improves prior |
| Hubbard/square_64_P_32_8 | -141023/250000 | -564092/15625 | HUB-FIN-PQG-DIRECT | ready; improves prior |


## BOSE-23 — eight exact finite Bose-Hubbard lower bounds (all official finite cells in this family) — superseded by BOSE-23R

[Original weighted 2×3 local proof, positive integer witnesses, source metadata and verifier](https://github.com/jjoshua2/open-problems/tree/b7c0199f75c6076c71e00b6b3e1fa87cb0f351db/research/certified-bose-hubbard-finite), archive `b7c0199f75c6076c71e00b6b3e1fa87cb0f351db`. Unit-filled repulsive square periodic Bose–Hubbard, t=1, U n(n−1)/2, actual finite geometry. Weighted overlapping rectangle gives exactly the full physical hopping and onsite terms; a local chemical shift cancels in the fixed-total-boson sector. Positive occupation-basis test vectors give an integer row-sum PSD certificate on every checked local particle sector. An exact increasing quadratic lower bounds all higher occupations, so there is no local occupancy cutoff. Root independently replayed all 26,026 expanded integer inequalities and five tail checks using BigInt, then downloaded and replayed the pinned standalone Python checker with all eight finite geometry and metadata checks passing. Floor storage total N times per-site (not Pauli convention). All eight newly covered; no official QMBL acceptance and no claim of a globally strongest proof. Distinct total 571.

| QMBL instance | Certified physical lower E/site (t) | QMBL storage total lower E (t) | Method/proof key | Status |
|---|---:|---:|---|---|
| BoseHubbard/square_64_P_b64_U8.5 | -180996/100000 | -11583744/100000 | BOSE-23 | superseded; retained |
| BoseHubbard/square_100_P_b100_U16 | -96893/100000 | -9689300/100000 | BOSE-23 | superseded; retained |
| BoseHubbard/square_64_P_b64_U16.8 | -91759/100000 | -5872576/100000 | BOSE-23 | superseded; retained |
| BoseHubbard/square_144_P_b144_U16.8 | -91759/100000 | -13213296/100000 | BOSE-23 | superseded; retained |
| BoseHubbard/square_256_P_b256_U16.8 | -91759/100000 | -23490304/100000 | BOSE-23 | superseded; retained |
| BoseHubbard/square_400_P_b400_U16.8 | -91759/100000 | -36703600/100000 | BOSE-23 | superseded; retained |
| BoseHubbard/square_64_P_b64_U17 | -90552/100000 | -5795328/100000 | BOSE-23 | superseded; retained |
| BoseHubbard/square_100_P_b100_U20 | -75503/100000 | -7550300/100000 | BOSE-23 | superseded; retained |

## BOSE-23R — reweighted six-site Bose–Hubbard certificate (eight tighter existing bounds)

[Versioned proof, integer witnesses, verifier and metadata](https://github.com/jjoshua2/open-problems/tree/25cecd0d44b939eddbc7104476d3f23fe9d7af4f/research/certified-bose-hubbard-reweighted), archive `25cecd0d44b939eddbc7104476d3f23fe9d7af4f`. The two orientations of a 2×3 patch now average rebalanced hoppings and a larger onsite weight at the two middle sites. Exact coverage of each finite torus, 30,394 positive-vector integer inequalities and five monotonic analytic tails independently replayed; no occupation cutoff. All eight existing floors improve by 0.02321–0.03332 physical t/site, same cluster size and same Hamiltonian. Older witnesses above remain available. No official acceptance, phase claim or globally-best claim. Distinct count unchanged by this batch.

| QMBL instance | Certified physical lower E/site (t) | QMBL storage total lower E (t) | Method/proof key | Status |
|---|---:|---:|---|---|
| BoseHubbard/square_64_P_b64_U8.5 | -177664/100000 | -11370496/100000 | BOSE-23R | superseded by BOSE-24; retained |
| BoseHubbard/square_100_P_b100_U16 | -94163/100000 | -9416300/100000 | BOSE-23R | superseded by BOSE-24; retained |
| BoseHubbard/square_64_P_b64_U16.8 | -89111/100000 | -5703104/100000 | BOSE-23R | superseded by BOSE-24; retained |
| BoseHubbard/square_144_P_b144_U16.8 | -89111/100000 | -12831984/100000 | BOSE-23R | superseded by BOSE-24; retained |
| BoseHubbard/square_256_P_b256_U16.8 | -89111/100000 | -22812416/100000 | BOSE-23R | superseded by BOSE-24; retained |
| BoseHubbard/square_400_P_b400_U16.8 | -89111/100000 | -35644400/100000 | BOSE-23R | superseded by BOSE-24; retained |
| BoseHubbard/square_64_P_b64_U17 | -87926/100000 | -5627264/100000 | BOSE-23R | superseded by BOSE-24; retained |
| BoseHubbard/square_100_P_b100_U20 | -73182/100000 | -7318200/100000 | BOSE-23R | superseded by BOSE-24; retained |

## HEG3D-CAR-MULTI — 58 tighter attributed finite 3D electron-gas floors

[Full proof, exact selected witnesses, finite metadata, replay code and negative controls](https://github.com/jjoshua2/open-problems/tree/354616b1f518b75fcb74be91ced251b8e055f3c4/research/certified-heg3d-revised-multimode), archive `354616b1f518b75fcb74be91ced251b8e055f3c4`. The revised multimode CAR theorem/witness is credited explicitly to detochenko [LeftToSolve #350635](https://github.com/lefttosolve2/open-math-agents/pull/350635), pinned source head `25323ffd66b9aefa717bfda79d675f2e8bcf51a5` (which credits our overlapping-function insight #352629). Independent outward continuum replay certifies 0.50094 Ha/e at rs=1, close to the source's claimed 0.50095; its upper claim is not independently audited. Finite adaptation independently checks actual cubic periodic Gamma cells, spin counts, mode norms, Ewald constants and omitted Gaussian tails. 58 strict better floors among 68 tested existing instances; ten failed to improve and four N246 rows were not tested at bounded compute cap. A valid weighted mode-price extension had zero added gains across 11 matched controls. Root independently checked source records, all 58 rational improvements and exact stored totals against the previous strongest registry, 120 exact Fock controls and three selected finite witness replays. Older witnesses preserved; distinct count unchanged. Neither the continuum nor finite floors are variational upper energies or official accepted QMBL records.

| QMBL instance | Certified physical lower E/e (Ha) | QMBL storage total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG3D/sc_7_P_7_0_2 | 72771/1000000 | 509397/1000000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_7_P_7_0_20 | -38529/1000000 | -269703/1000000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_7_P_7_0_50 | -683/40000 | -4781/40000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_14_P_7_7_0.1 | 105981053/1000000 | 741867371/500000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_14_P_7_7_0.2 | 4993493/200000 | 34954451/100000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_14_P_7_7_0.3 | 10417683/1000000 | 72923781/500000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_14_P_7_7_0.4 | 5478027/1000000 | 38346189/500000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_14_P_7_7_0.5 | 3261509/1000000 | 22830563/500000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_14_P_7_7_0.6 | 1047597/500000 | 7333179/250000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_14_P_7_7_0.7 | 707309/500000 | 4951163/250000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_14_P_7_7_0.8 | 987587/1000000 | 6913109/500000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_14_P_7_7_0.9 | 5639/8000 | 39473/4000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_14_P_7_7_1 | 253507/500000 | 1774549/250000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_14_P_7_7_2 | -7841/100000 | -54887/50000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_14_P_7_7_3 | -119343/1000000 | -835401/500000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_14_P_7_7_4 | -7537/62500 | -52759/31250 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_14_P_7_7_6 | -101523/1000000 | -710661/500000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_14_P_7_7_7 | -45837/500000 | -320859/250000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_14_P_7_7_8 | -41773/500000 | -292411/250000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_14_P_7_7_9 | -38369/500000 | -268583/250000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_14_P_7_7_10 | -2837/40000 | -19859/20000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_14_P_7_7_15 | -12859/250000 | -90013/125000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_14_P_7_7_20 | -40311/1000000 | -282177/500000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_14_P_7_7_30 | -3503/125000 | -24521/62500 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_14_P_7_7_40 | -4297/200000 | -30079/100000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_19_P_19_0_2 | 52069/1000000 | 989311/1000000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_19_P_19_0_20 | -7799/200000 | -148181/200000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_27_P_27_0_2 | 13163/250000 | 355401/250000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_27_P_27_0_30 | -109/4000 | -2943/4000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_27_P_27_0_50 | -17093/1000000 | -461511/1000000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_38_P_19_19_0.5 | 3033521/1000000 | 57636899/500000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_38_P_19_19_1 | 453939/1000000 | 8624841/500000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_38_P_19_19_2 | -23133/250000 | -439527/125000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_54_P_27_27_0.5 | 609521/200000 | 16457067/100000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_54_P_27_27_1 | 458749/1000000 | 12386223/500000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_54_P_27_27_2 | -89813/1000000 | -2424951/500000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_54_P_27_27_3 | -125301/1000000 | -3383127/500000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_54_P_27_27_4 | -24707/200000 | -667089/100000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_54_P_27_27_5 | -23031/200000 | -621837/100000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_54_P_27_27_7.5 | -44231/500000 | -1194237/250000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_54_P_27_27_10 | -35679/500000 | -963333/250000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_54_P_27_27_15 | -51527/1000000 | -1391229/500000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_54_P_27_27_20 | -20173/500000 | -544671/250000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_66_P_33_33_1 | 483389/1000000 | 15951837/500000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_66_P_33_33_2 | -82517/1000000 | -2723061/500000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_66_P_33_33_5 | -114213/1000000 | -3769029/500000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_66_P_33_33_10 | -35609/500000 | -1175097/250000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_66_P_33_33_20 | -20139/500000 | -664587/250000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_114_P_57_57_0.5 | 656399/200000 | 37414743/100000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_114_P_57_57_1 | 515327/1000000 | 29373639/500000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_114_P_57_57_2 | -77823/1000000 | -4435911/500000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_114_P_57_57_5 | -114603/1000000 | -6532371/500000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_114_P_57_57_10 | -35659/500000 | -2032563/250000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_114_P_57_57_20 | -5041/125000 | -287337/62500 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_162_P_81_81_1 | 95587/200000 | 7742547/100000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_162_P_81_81_5 | -114907/1000000 | -9307467/500000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_162_P_81_81_10 | -71559/1000000 | -5796279/500000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |
| HEG3D/sc_162_P_81_81_20 | -40353/1000000 | -3268593/500000 | HEG3D-CAR-MULTI | ready; attributed finite transfer |

## HUB-EXT28-COMPACT — complementary upper audit and weaker compact historical lower

[Joint proof and credited audit](https://github.com/jjoshua2/open-problems/tree/7273375c41b63c12c782d71f1fc6fdb11028455a/research/certified-hubbard-complementary-upper), archive `7273375c41b63c12c782d71f1fc6fdb11028455a`: exact reverified compact/repaired 8×8 P, 28+28, U/t=8 lower −0.844222/site = −422111/500000 t/site, stored total −3376888/62500 t. This lower is weaker than the strongest standalone −0.844179/site and is retained only as the practical single-file certificate with credited raidwaleed upper −0.68782524/site. Independent replay and checks passed; no new instance or official acceptance. See [frontier comparison](BEST_KNOWN_COMPARISONS.md).

## HEG3D-CAR-MULTI-N246 — last four finite 246-electron transfers

[Proof, code, exact rational inputs, independent Fraction geometry and selected replay](https://github.com/jjoshua2/open-problems/tree/031447935ee2e1e68e158b20e5533de7c2616693/research/certified-heg3d-revised-n246), archive `031447935ee2e1e68e158b20e5533de7c2616693`. Completes the four previously untested cubic periodic Gamma N=246, 123+123 entries in the attributed revised multimode transfer. All four tightened. Shared signed reciprocal grid traversal uses exact squared distances and omits only identically zero terms, with all 23 SC14 controls unchanged. Selected witnesses independently replayed; root repeated exact 119825-point multiplicity and mode norm checks, all four source metadata/previous floors and exact totals. Previous 58 + four = 62 improvements of 72 tested, ten misses, no remaining untested row. No new distinct instances or official acceptance. The source theorem/witness is credited to detochenko #350635.

| QMBL instance | Certified physical lower E/e (Ha) | QMBL storage total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG3D/sc_246_P_123_123_1 | 254177/500000 | 31263771/250000 | HEG3D-CAR-MULTI-N246 | ready; attributed finite transfer |
| HEG3D/sc_246_P_123_123_5 | -22929/200000 | -2820267/100000 | HEG3D-CAR-MULTI-N246 | ready; attributed finite transfer |
| HEG3D/sc_246_P_123_123_10 | -71369/1000000 | -8778387/500000 | HEG3D-CAR-MULTI-N246 | ready; attributed finite transfer |
| HEG3D/sc_246_P_123_123_20 | -20169/500000 | -2480787/250000 | HEG3D-CAR-MULTI-N246 | ready; attributed finite transfer |

## BOSE-24 — weighted 2×4 Bose–Hubbard patch (eight tighter existing bounds)

[Exact frozen proof, regenerated weights, independent integer checker and geometry](https://github.com/jjoshua2/open-problems/tree/2769eccc886afaaecab6f64e6e310b8a8c244da5/research/certified-bose-hubbard-2x4), archive `2769eccc886afaaecab6f64e6e310b8a8c244da5`. Same eight official unit-filled periodic square cells and source metadata. Averages both translated orientations of 2×4; balanced hopping and weighted onsite interactions give exact full Hamiltonian. Positive integer test-vector inequalities independently replayed using both Node and a separately implemented Python BigInt-equivalent integer checker: 943,806 rows, five monotone unbounded occupation tails, all finite geometries. Every earlier BOSE-23R floor improves 0.02664–0.04011 t/site. Older witnesses retained. No new distinct instances, upper/variational records, phase claim or official QMBL lower acceptance.

| QMBL instance | Certified physical lower E/site (t) | QMBL storage total lower E (t) | Method/proof key | Status |
|---|---:|---:|---|---|
| BoseHubbard/square_64_P_b64_U8.5 | -17500/10000 | -1120000/10000 | BOSE-24 | ready; improves BOSE-23R |
| BoseHubbard/square_100_P_b100_U16 | -9020/10000 | -902000/10000 | BOSE-24 | ready; improves BOSE-23R |
| BoseHubbard/square_64_P_b64_U16.8 | -8510/10000 | -544640/10000 | BOSE-24 | ready; improves BOSE-23R |
| BoseHubbard/square_144_P_b144_U16.8 | -8510/10000 | -1225440/10000 | BOSE-24 | ready; improves BOSE-23R |
| BoseHubbard/square_256_P_b256_U16.8 | -8510/10000 | -2178560/10000 | BOSE-24 | ready; improves BOSE-23R |
| BoseHubbard/square_400_P_b400_U16.8 | -8510/10000 | -3404000/10000 | BOSE-24 | ready; improves BOSE-23R |
| BoseHubbard/square_64_P_b64_U17 | -8410/10000 | -538240/10000 | BOSE-24 | ready; improves BOSE-23R |
| BoseHubbard/square_100_P_b100_U20 | -6980/10000 | -698000/10000 | BOSE-24 | ready; improves BOSE-23R |

## HEG3D-BALLMIX — original finite compact charge-mixture transfer, 34 tighter existing lower bounds

[Full proof, signed Fourier arithmetic, exact rational charge mixture, 37-case screen and selected replays](https://github.com/jjoshua2/open-problems/tree/6c72bd4a883a767040b423e0ad27c4cb342c2a7f/research/certified-heg3d-ball-mixture-finite), archive `6c72bd4a883a767040b423e0ad27c4cb342c2a7f`. Thirty-four of 37 tested SC/Gamma equal-spin finite QMBL gases improved over the strongest earlier registry floors: 22/23 N=14, 9/10 N=54, 3/4 N=246. The three misses are preserved as negative controls. Uses positive compact radial smearing and the exact periodic Ewald pair/self/background identity, not an infinite-volume floor substituted into a finite system; omitted image terms are nonnegative. Signed Fourier coefficients, finite CAR normalization and Pauli filling are checked with rigorous outward interval/rational arithmetic. Underlying multimode CAR theorem/witness credited to detochenko #350635; original positive solid-ball mixture and finite transfer jjoshua2. Every exact floor and total independently compared to metadata and prior; second CPU replay reproduced all 34 floors exactly. No new distinct instances, upper records, or accepted lower category.

| QMBL instance | Certified physical lower E/e (Ha) | QMBL storage total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG3D/sc_14_P_7_7_0.1 | 530083/5000 | 3710581/2500 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_14_P_7_7_0.2 | 12492739/500000 | 87449173/250000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_14_P_7_7_0.3 | 10429691/1000000 | 73007837/500000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_14_P_7_7_0.4 | 5487033/1000000 | 38409231/500000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_14_P_7_7_0.5 | 1634357/500000 | 11440499/250000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_14_P_7_7_0.6 | 2101199/1000000 | 14708393/500000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_14_P_7_7_0.7 | 354941/250000 | 2484587/125000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_14_P_7_7_0.8 | 49593/50000 | 347151/25000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_14_P_7_7_0.9 | 88321/125000 | 618247/62500 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_14_P_7_7_1 | 507213/1000000 | 3550491/500000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_14_P_7_7_2 | -64819/1000000 | -453733/500000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_14_P_7_7_4 | -119057/1000000 | -833399/500000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_14_P_7_7_5 | -6853/62500 | -47971/31250 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_14_P_7_7_6 | -99743/1000000 | -698201/500000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_14_P_7_7_7 | -90883/1000000 | -636181/500000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_14_P_7_7_8 | -83007/1000000 | -581049/500000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_14_P_7_7_9 | -38187/500000 | -267309/250000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_14_P_7_7_10 | -70607/1000000 | -494249/500000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_14_P_7_7_15 | -51073/1000000 | -357511/500000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_14_P_7_7_20 | -1997/50000 | -13979/25000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_14_P_7_7_30 | -2783/100000 | -19481/50000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_14_P_7_7_40 | -1067/50000 | -7469/25000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_54_P_27_27_0.5 | 3054291/1000000 | 82465857/500000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_54_P_27_27_1 | 114763/250000 | 3098601/125000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_54_P_27_27_2 | -76713/1000000 | -2071251/500000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_54_P_27_27_4 | -122409/1000000 | -3305043/500000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_54_P_27_27_5 | -55969/500000 | -1511163/250000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_54_P_27_27_7.5 | -21931/250000 | -592137/125000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_54_P_27_27_10 | -35533/500000 | -959391/250000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_54_P_27_27_15 | -5123/100000 | -138321/50000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_54_P_27_27_20 | -1999/50000 | -53973/25000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_246_P_123_123_5 | -55623/500000 | -6841629/250000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_246_P_123_123_10 | -35531/500000 | -4370313/250000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |
| HEG3D/sc_246_P_123_123_20 | -39991/1000000 | -4918893/500000 | HEG3D-BALLMIX | ready; original finite compact-smearing improvement |

## HUB-EXT36 — original axial two-hop moment extension

[Full exact certificate, attributed source, code, matched control, independent replay and optimizer restart state](https://github.com/jjoshua2/open-problems/tree/caee0ea1c6ccc347e91a1aa6b091cda4b780b965/research/certified-hubbard-pqg-ext36), archive `caee0ea1c6ccc347e91a1aa6b091cda4b780b965`. Finite periodic 8×8 Hubbard U/t=8, 28+28 particles. Adds eight D4-closed ordered collinear nearest/second-neighbor pairs to the prior PQG+local-moment ext28 relaxation. Outward exact lower −210367/250000 t/site (raw rational −12800247272044619594144614521359/15211807202738752817960438464512) from independently replayed Gram/residual/radical-phase checks, source metadata blob d89ea4d6063f459e5d64b66eaa7623a83a7a942a. Corrected bound improves previous original −0.844179 by 0.002711/site and attributed external −0.848365 by 0.006897/site. Matched numerical 1000-step ext28 warm continuation failed to improve previous exact floor; ext36 proposal was 0.002373/site stronger, supporting operator augmentation rather than just extra optimization. Control proposals are not certified; archive contains exact witness, original source and independent root replay of identical fraction. Underlying detochenko #346726 framework credited. The full certificate is separate from compressed LeftToSolve submission work; no new distinct instance or official lower-bound acceptance.

| QMBL instance | Certified physical lower E/site (t) | QMBL storage total lower E (t) | Method/proof key | Status |
|---|---:|---:|---|---|
| Hubbard/square_64_P_28_8 | -210367/250000 | -841468/15625 | HUB-EXT36 | ready; original stronger lower |

## HEG3D-BALLMIX-REST — original finite charge-mixture transfer to four additional sizes

[Proof, code, all 18 exact witnesses and controls, including tighter mode normalization](https://github.com/jjoshua2/open-problems/tree/c9ff15b0197e3b007955052c4e6c4b9ecb8d575d/research/certified-heg3d-ball-mixture-remaining), archive `c9ff15b0197e3b007955052c4e6c4b9ecb8d575d`. All 18 equal-spin cubic periodic Gamma instances at N=38,66,114,162 improved over strongest prior floors, independently root-replayed exactly and matched official metadata, rational totals and strict CAR norm checks. The N114 rs=1 difficult case improved from 0.515327 to 0.515815 Ha/e after rational normalization tightened to ~4 parts per million below 1 while remaining strictly less than 1 by exact Fraction audit. Combined with 34 earlier wins: 52/55 equal-spin existing instances tightened. Three prior misses retained; followup tested separately. Underlying multimode CAR theorem/witness credited to detochenko #350635. New positive compact solid-ball mixture with finite Ewald image/self/background decomposition and signed Fourier interval evaluation is original transfer. No new distinct rows or official accepted lower-bound category.

| QMBL instance | Certified physical lower E/e (Ha) | QMBL storage total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG3D/sc_38_P_19_19_0.5 | 1901/625 | 72238/625 | HEG3D-BALLMIX-REST | ready; original finite compact-smearing improvement |
| HEG3D/sc_38_P_19_19_1 | 227181/500000 | 4316439/250000 | HEG3D-BALLMIX-REST | ready; original finite compact-smearing improvement |
| HEG3D/sc_38_P_19_19_2 | -77577/1000000 | -1473963/500000 | HEG3D-BALLMIX-REST | ready; original finite compact-smearing improvement |
| HEG3D/sc_66_P_33_33_1 | 60661/125000 | 2001813/62500 | HEG3D-BALLMIX-REST | ready; original finite compact-smearing improvement |
| HEG3D/sc_66_P_33_33_2 | -14149/200000 | -466917/100000 | HEG3D-BALLMIX-REST | ready; original finite compact-smearing improvement |
| HEG3D/sc_66_P_33_33_5 | -111139/1000000 | -3667587/500000 | HEG3D-BALLMIX-REST | ready; original finite compact-smearing improvement |
| HEG3D/sc_66_P_33_33_10 | -8859/125000 | -292347/62500 | HEG3D-BALLMIX-REST | ready; original finite compact-smearing improvement |
| HEG3D/sc_66_P_33_33_20 | -9983/250000 | -329439/125000 | HEG3D-BALLMIX-REST | ready; original finite compact-smearing improvement |
| HEG3D/sc_114_P_57_57_0.5 | 20573/6250 | 1172661/3125 | HEG3D-BALLMIX-REST | ready; original finite compact-smearing improvement |
| HEG3D/sc_114_P_57_57_1 | 103163/200000 | 5880291/100000 | HEG3D-BALLMIX-REST | ready; original finite compact-smearing improvement |
| HEG3D/sc_114_P_57_57_2 | -67299/1000000 | -3836043/500000 | HEG3D-BALLMIX-REST | ready; original finite compact-smearing improvement |
| HEG3D/sc_114_P_57_57_5 | -55619/500000 | -3170283/250000 | HEG3D-BALLMIX-REST | ready; original finite compact-smearing improvement |
| HEG3D/sc_114_P_57_57_10 | -35481/500000 | -2022417/250000 | HEG3D-BALLMIX-REST | ready; original finite compact-smearing improvement |
| HEG3D/sc_114_P_57_57_20 | -19983/500000 | -1139031/250000 | HEG3D-BALLMIX-REST | ready; original finite compact-smearing improvement |
| HEG3D/sc_162_P_81_81_1 | 119579/250000 | 9685899/125000 | HEG3D-BALLMIX-REST | ready; original finite compact-smearing improvement |
| HEG3D/sc_162_P_81_81_5 | -111797/1000000 | -9055557/500000 | HEG3D-BALLMIX-REST | ready; original finite compact-smearing improvement |
| HEG3D/sc_162_P_81_81_10 | -7121/100000 | -576801/50000 | HEG3D-BALLMIX-REST | ready; original finite compact-smearing improvement |
| HEG3D/sc_162_P_81_81_20 | -40019/1000000 | -3241539/500000 | HEG3D-BALLMIX-REST | ready; original finite compact-smearing improvement |

## HEG3D-BALLMIX-POLAR — original fully spin-polarized finite transfer

[Proof, actual single-spin finite grids, all screen and selected replay controls](https://github.com/jjoshua2/open-problems/tree/c7106da24055df633192327378553a1b497ca441/research/certified-heg3d-ball-mixture-polarized), archive `c7106da24055df633192327378553a1b497ca441`. Thirteen of 17 existing fully spin-polarized SC/Gamma bounds at N=7,19,27 improved; four misses retained. Uses the same exact finite Ewald compact-smearing decomposition, radial CAR witness at stretch 6/5, mode normalization using actual one-spin sector, and signed Fourier coefficient. Root exact audit matched every finite instance, norm guard, rational total and prior; independently replayed all 13 exact outward floors identically. Original compact solid-ball mixture and finite transfer credited separately from detochenko #350635 source theorem/witness. Maximum gains at rs=1: 0.023665, 0.025591 and 0.026282 Ha/e. No new distinct rows or official accepted lower category.

| QMBL instance | Certified physical lower E/e (Ha) | QMBL storage total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG3D/sc_7_P_7_0_1 | 212147/200000 | 1485029/200000 | HEG3D-BALLMIX-POLAR | ready; original finite compact-smearing improvement |
| HEG3D/sc_7_P_7_0_2 | 8309/100000 | 58163/100000 | HEG3D-BALLMIX-POLAR | ready; original finite compact-smearing improvement |
| HEG3D/sc_7_P_7_0_20 | -767/20000 | -5369/20000 | HEG3D-BALLMIX-POLAR | ready; original finite compact-smearing improvement |
| HEG3D/sc_7_P_7_0_50 | -53/3125 | -371/3125 | HEG3D-BALLMIX-POLAR | ready; original finite compact-smearing improvement |
| HEG3D/sc_19_P_19_0_1 | 973331/1000000 | 18493289/1000000 | HEG3D-BALLMIX-POLAR | ready; original finite compact-smearing improvement |
| HEG3D/sc_19_P_19_0_2 | 30513/500000 | 579747/500000 | HEG3D-BALLMIX-POLAR | ready; original finite compact-smearing improvement |
| HEG3D/sc_19_P_19_0_10 | -67311/1000000 | -1278909/1000000 | HEG3D-BALLMIX-POLAR | ready; original finite compact-smearing improvement |
| HEG3D/sc_19_P_19_0_20 | -4853/125000 | -92207/125000 | HEG3D-BALLMIX-POLAR | ready; original finite compact-smearing improvement |
| HEG3D/sc_27_P_27_0_1 | 244133/250000 | 6591591/250000 | HEG3D-BALLMIX-POLAR | ready; original finite compact-smearing improvement |
| HEG3D/sc_27_P_27_0_2 | 31517/500000 | 850959/500000 | HEG3D-BALLMIX-POLAR | ready; original finite compact-smearing improvement |
| HEG3D/sc_27_P_27_0_10 | -33571/500000 | -906417/500000 | HEG3D-BALLMIX-POLAR | ready; original finite compact-smearing improvement |
| HEG3D/sc_27_P_27_0_30 | -13523/500000 | -365121/500000 | HEG3D-BALLMIX-POLAR | ready; original finite compact-smearing improvement |
| HEG3D/sc_27_P_27_0_50 | -16973/1000000 | -458271/1000000 | HEG3D-BALLMIX-POLAR | ready; original finite compact-smearing improvement |

## HEG3D-BALLMIX-RESCUE — all three original equal-spin misses recovered

[Exact proof, tighter strict CAR mode norms, initial negative controls and independent replay](https://github.com/jjoshua2/open-problems/tree/b56d64e6665fcbe815dcfaebf1830fdb41af9e76/research/certified-heg3d-ball-mixture-misses), archive `b56d64e6665fcbe815dcfaebf1830fdb41af9e76`. Three separate rational witness refinements recover N14 rs=3, N54 rs=3 and N246 rs=1. Norms are still strictly below 1 with exact Fraction audit; all three exact outward floors independently reproduced and source geometry verified. Gains 177, 233, 398 microHa/e respectively. Now **55/55 equal-spin SC/Gamma** existing QMBL gas rows tightened relative to prior registry; combined with 13/17 polarized baseline, 68/72. Original positive compact charge mixture and finite Ewald transfer; underlying detochenko #350635 multimode theorem credited. No new distinct finite rows or official accepted lower-bound category.

| QMBL instance | Certified physical lower E/e (Ha) | QMBL storage total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG3D/sc_14_P_7_7_3 | -59583/500000 | -417081/250000 | HEG3D-BALLMIX-RESCUE | ready; original finite compact-smearing improvement |
| HEG3D/sc_54_P_27_27_3 | -31267/250000 | -844209/125000 | HEG3D-BALLMIX-RESCUE | ready; original finite compact-smearing improvement |
| HEG3D/sc_246_P_123_123_1 | 31797/62500 | 3911031/31250 | HEG3D-BALLMIX-RESCUE | ready; original finite compact-smearing improvement |

## HEG3D-BALLMIX-POLAR-REST — three more polarized rows via orbital-support stretch

[Exact new witnesses, all stretch controls and independent replay](https://github.com/jjoshua2/open-problems/tree/99674e7a29bd0b4c54def08cb5473735145192b9/research/certified-heg3d-ball-mixture-polarized-stretch), archive `99674e7a29bd0b4c54def08cb5473735145192b9`. Changing the auxiliary radial witness support from stretch 6/5 to 11/10 or 23/20 (not changing the Hamiltonian) yields three further tighter finite polarized floors, exact norm checks for each grid and all three root-replayed. N7 rs=5 remains a no-win after nine additional bounded lower stretches; [negative-control archive](https://github.com/jjoshua2/open-problems/tree/b2fec7d7df96eef1e6bddb8441d8fbcb9e622219/research/certified-heg3d-ball-mixture-polarized-n7-negative) preserves exact inputs and screen, best candidate −0.090298 below prior Gaussian −0.089340, which remains active. **Final original compact-smearing sweep 71/72** SC periodic Gamma HEG3D rows tightened: 55/55 equal-spin and 16/17 fully polarized. No additional distinct rows, new accepted upper records or official lower category. Underlying CAR theorem/witness credited to detochenko #350635, compact charge-mixture and finite transfer original.

| QMBL instance | Certified physical lower E/e (Ha) | QMBL storage total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG3D/sc_7_P_7_0_10 | -65549/1000000 | -458843/1000000 | HEG3D-BALLMIX-POLAR-REST | ready; original finite compact-smearing improvement |
| HEG3D/sc_19_P_19_0_5 | -47481/500000 | -902139/500000 | HEG3D-BALLMIX-POLAR-REST | ready; original finite compact-smearing improvement |
| HEG3D/sc_27_P_27_0_5 | -94749/1000000 | -2558223/1000000 | HEG3D-BALLMIX-POLAR-REST | ready; original finite compact-smearing improvement |

## SOS-SQ — sums of squares in momentum space for 41 square J1–J2 cells (added 2026-12-24 by Claude, thread "Prove lower bounds for our records")

Tightens 41 existing rows; no new instances. The gaps to the best known energies shrink from 2.8–10.3% to 0.6–4.4%. [Pinned code, proof and certificates](https://github.com/jjoshua2/open-problems/tree/dd28422409df0eef45f7903e6e571b18f8d91c57/research/proved-bounds/squares), commit `dd28422409df0eef45f7903e6e571b18f8d91c57`. Older rows stay valid.

- **SOS:** one certificate per cell and coupling. Gram matrices of translated spin operators (up to four spins) and the ground-state condition <O' [H, O]> ≥ 0 are positive for the symmetrised ground state; a positive combination of them plus <[H, A]> = 0 adds up to H minus the floor. The proof text is in the folder's README.
- **SOS-line:** straight line between two SOS floors of the same cell; valid because E0 is concave in J2.
- **Replay:** `python3 squares/replay.py` (all, about an hour on one core) or `python3 squares/replay.py square10_1-2`. Needs numpy, scipy and g++; 1 to 6 GB.
- **Kind of proof:** double precision with every rounding error bounded (about 1e-9 per site), not exact arithmetic. Values are rounded down.
- **Checks:** all certificates were replayed from an exported copy. A separate agent tried to break the method: an independently written program reproduced the identity at 4×4, 6×6 and 8×8, and the floors stayed below exact energies in 8 cases (`trials/breaker/REPORT.md`).
- **Prior art:** the relaxation follows arXiv:2604.01555 (solver values without certificates, 10×10; all eight of its couplings are improved here) and the plain-square certificate of mrcoven94 ([LTS #277352](https://github.com/lefttosolve2/open-math-agents/pull/277352)). No code was taken from either.

| QMBL instance | Certified lower E/site | QMBL storage total lower | Key | Status |
|---|---:|---:|---|---|
| J1J2/square_64_P_0.1 | -0.63680818 S·S | -163.02289408 (Pauli) | SOS `square8_1-10` | ready |
| J1J2/square_64_P_0.2 | -0.59880251 S·S | -153.29344256 (Pauli) | SOS `square8_1-5` | ready |
| J1J2/square_64_P_0.3 | -0.56361681 S·S | -144.28590336 (Pauli) | SOS `square8_3-10` | ready |
| J1J2/square_64_P_0.4 | -0.53266304 S·S | -136.36173824 (Pauli) | SOS `square8_2-5` | ready |
| J1J2/square_64_P_0.45 | -0.51955144 S·S | -133.00516864 (Pauli) | SOS `square8_9-20` | ready |
| J1J2/square_64_P_0.48 | -0.51275869 S·S | -131.26622464 (Pauli) | SOS `square8_12-25` | ready |
| J1J2/square_64_P_0.5 | -0.50884047 S·S | -130.26316032 (Pauli) | SOS `square8_1-2` | ready |
| J1J2/square_64_P_0.52 | -0.5052585 S·S | -129.346176 (Pauli) | SOS `square8_13-25` | ready |
| J1J2/square_64_P_0.55 | -0.50123513 S·S | -128.31619328 (Pauli) | SOS `square8_11-20` | ready |
| J1J2/square_64_P_0.65 | -0.51219746 S·S | -131.12254976 (Pauli) | SOS `square8_13-20` | ready |
| J1J2/square_64_P_0.7 | -0.53427563 S·S | -136.77456128 (Pauli) | SOS `square8_7-10` | ready |
| J1J2/square_64_P_0.8 | -0.5899371 S·S | -151.0238976 (Pauli) | SOS `square8_4-5` | ready |
| J1J2/square_64_P_0.9 | -0.65127141 S·S | -166.72548096 (Pauli) | SOS `square8_9-10` | ready |
| J1J2/square_64_P_1 | -0.71509667 S·S | -183.06474752 (Pauli) | SOS `square8_1-1` | ready |
| J1J2/square_100_P_0.1 | -0.6358624 S·S | -254.34496 (Pauli) | SOS `square10_1-10` | ready |
| J1J2/square_100_P_0.2 | -0.59802711 S·S | -239.210844 (Pauli) | SOS `square10_1-5` | ready |
| J1J2/square_100_P_0.3 | -0.5635233 S·S | -225.40932 (Pauli) | SOS `square10_3-10` | ready |
| J1J2/square_100_P_0.4 | -0.53223553 S·S | -212.894212 (Pauli) | SOS `square10_2-5` | ready |
| J1J2/square_100_P_0.44 | -0.5214771 S·S | -208.59084 (Pauli) | SOS `square10_11-25` | ready |
| J1J2/square_100_P_0.45 | -0.51900776 S·S | -207.603104 (Pauli) | SOS `square10_9-20` | ready |
| J1J2/square_100_P_0.46 | -0.51662123 S·S | -206.648492 (Pauli) | SOS `square10_23-50` | ready |
| J1J2/square_100_P_0.48 | -0.51216263 S·S | -204.865052 (Pauli) | SOS `square10_12-25` | ready |
| J1J2/square_100_P_0.5 | -0.5082016 S·S | -203.28064 (Pauli) | SOS `square10_1-2` | ready |
| J1J2/square_100_P_0.55 | -0.50043598 S·S | -200.174392 (Pauli) | SOS `square10_11-20` | ready |
| J1J2/square_100_P_0.6 | -0.49871562 S·S | -199.486248 (Pauli) | SOS `square10_3-5` | ready |
| J1J2/square_100_P_0.65 | -0.51018052 S·S | -204.072208 (Pauli) | SOS `square10_13-20` | ready |
| J1J2/square_100_P_0.7 | -0.53230434 S·S | -212.921736 (Pauli) | SOS `square10_7-10` | ready |
| J1J2/square_100_P_0.8 | -0.58744463 S·S | -234.977852 (Pauli) | SOS `square10_4-5` | ready |
| J1J2/square_100_P_0.9 | -0.64824948 S·S | -259.299792 (Pauli) | SOS `square10_9-10` | ready |
| J1J2/square_100_P_1 | -0.71157021 S·S | -284.628084 (Pauli) | SOS `square10_1-1` | ready |
| J1J2/square_100_P_1.2 | -0.84202849 S·S | -336.811396 (Pauli) | SOS `square10_6-5` | ready |
| J1J2/square_100_P_1.5 | -1.04200221 S·S | -416.800884 (Pauli) | SOS `square10_3-2` | ready |
| J1J2/square_144_P_0.44 | -0.52177593 S·S | -300.54293568 (Pauli) | SOS `square12_11-25` | ready |
| J1J2/square_144_P_0.45 | -0.51947564 S·S | -299.21796864 (Pauli) | SOS-line, J2 11/25 and 1/2 | ready |
| J1J2/square_144_P_0.46 | -0.51717535 S·S | -297.8930016 (Pauli) | SOS-line, J2 11/25 and 1/2 | ready |
| J1J2/square_144_P_0.48 | -0.51257477 S·S | -295.24306752 (Pauli) | SOS-line, J2 11/25 and 1/2 | ready |
| J1J2/square_144_P_0.5 | -0.50797419 S·S | -292.59313344 (Pauli) | SOS `square12_1-2` | ready |
| J1J2/square_144_P_0.52 | -0.50478815 S·S | -290.7579744 (Pauli) | SOS-line, J2 1/2 and 11/20 | ready |
| J1J2/square_144_P_0.55 | -0.50000907 S·S | -288.00522432 (Pauli) | SOS `square12_11-20` | ready |
| J1J2/square_144_P_0.6 | -0.4980599 S·S | -286.8825024 (Pauli) | SOS `square12_3-5` | ready |
| J1J2/square_196_P_0.5 | -0.50885913 S·S | -398.94555792 (Pauli) | SOS `square14_1-2` | ready |

## HUB-EXT36-HALF — three direct 8×8 half-filled proofs and four attractive-sector transfers

[Exact witnesses, proof generator, source, integer PH mapping controls and independent root replays](https://github.com/jjoshua2/open-problems/tree/aac5d10661094d1b5a96f489ffe62b73dea0ee41/research/certified-hubbard-pqg-ext36-half), archive `aac5d10661094d1b5a96f489ffe62b73dea0ee41`. Original extension of credited detochenko #346726 PQG/local-moment framework with ext36 axial operators and full particle-hole symmetry constraints valid for bipartite half-filled torus. Direct independent exact rational certificates U/t=2,4,6 at 32+32 particles: −1.179705, −0.890960, −0.695931 per site; all raw rational outputs independently reproduced byte-for-byte. Prior strongest floors −1.327604, −1.073100, −0.818596. Four additional exact lower transfers to U=−2/−4 via selective down-spin PH and SU(2) spectral inclusion from half-filled spin-balanced repulsive sector; the energy shift is −|U| N_up/64, not an asserted equality of ground states. Verified 6,272 integer Fock columns on P/PA bipartite cells and all 572 full-PH constraints on explicit mixtures; independent exact row/metadata/shift/total audits passed, actual target boundaries P. Numerical proposals only warm-transferred; no dependence on optimizer convergence. These seven tighten existing instances without adding distinct cases or official acceptance. Relative closure to listed AFQMC centers ~90%, 86%, 77% for U=2,4,6; AFQMC centers are comparators, not rigorous lower endpoints.

| QMBL instance | Certified physical lower E/site (t) | QMBL storage total lower E (t) | Method/proof key | Status |
|---|---:|---:|---|---|
| Hubbard/square_64_P_25_-4 | -122673/50000 | -490692/3125 | HUB-EXT36-HALF | ready; SU(2)/PH exact transfer |
| Hubbard/square_64_P_28_-2 | -410941/200000 | -410941/3125 | HUB-EXT36-HALF | ready; SU(2)/PH exact transfer |
| Hubbard/square_64_P_28_-4 | -8253/3125 | -528192/3125 | HUB-EXT36-HALF | ready; SU(2)/PH exact transfer |
| Hubbard/square_64_P_32_-4 | -36137/12500 | -578192/3125 | HUB-EXT36-HALF | ready; SU(2)/PH exact transfer |
| Hubbard/square_64_P_32_2 | -235941/200000 | -235941/3125 | HUB-EXT36-HALF | ready; direct exact witness |
| Hubbard/square_64_P_32_4 | -11137/12500 | -178192/3125 | HUB-EXT36-HALF | ready; direct exact witness |
| Hubbard/square_64_P_32_6 | -695931/1000000 | -695931/15625 | HUB-EXT36-HALF | ready; direct exact witness |

## HEG2D-COMPACT — original projected compact charge-mixture proof in the physical plane

[Finite 2D proof, kernel moments and exact rational Hankel interval checker, witnesses, all matched controls and independent replays](https://github.com/jjoshua2/open-problems/tree/6b545c8acf8534715aef20e976ab7b3829a7fe43/research/certified-heg2d-compact-projected-ball), archive `6b545c8acf8534715aef20e976ab7b3829a7fe43`. Four existing equal-spin square periodic Gamma N18 benchmarks improved over historical strongest certified floors **and** best matched Gaussian screen by 0.016059,0.002024,0.001598,0.001123 Ha/e at rs=.1,.5,1,2. Correct 2D projected 1/r Fourier coefficient nonnegative by 3D projection, exact compact background π E[D] not the 3D second moment; exact rational pair moments and outward 700-decimal Hankel series, finite Ewald self/background and nonnegative image potential. Independent checks of reference moment formula, direct rational sums, actual finite reciprocal geometry/CAR norm and selected identical root endpoints all passed. Retained old dimension-specific 2D 73-mode radial witness; transferring newer 3D radial witness NO-WIN on all four (negative controls frozen). Underlying detochenko #350635 CAR credited; original compact kernel and correct planar transfer. No new distinct instance, accepted lower category, upper record or phase claim. Further sizes tested separately.

| QMBL instance | Certified physical lower E/e (Ha) | QMBL storage total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG2D/square_18_P_9_9_0.1 | 1187223/31250 | 10685007/15625 | HEG2D-COMPACT | ready; original projected compact Coulomb kernel |
| HEG2D/square_18_P_9_9_0.5 | 25767/200000 | 231903/100000 | HEG2D-COMPACT | ready; original projected compact Coulomb kernel |
| HEG2D/square_18_P_9_9_1 | -18027/40000 | -162243/20000 | HEG2D-COMPACT | ready; original projected compact Coulomb kernel |
| HEG2D/square_18_P_9_9_2 | -370773/1000000 | -3336957/500000 | HEG2D-COMPACT | ready; original projected compact Coulomb kernel |

## HUB-EXT36-SMALL — direct 4×4 U2 and 6×6 U6/U8 half-filled lower bounds

[Exact proof, source, pinned geometry, all numerical initialization controls and independent root replays](https://github.com/jjoshua2/open-problems/tree/762ee178f89d346715adefb1d3cc3b98b98ddd74/research/certified-hubbard-pqg-ext36-small), archive `762ee178f89d346715adefb1d3cc3b98b98ddd74`. All three fixed half-filled periodic nearest-neighbor Hubbard entries strictly improve: 4×4 U=2 lower −1.133848 vs −1.188838 (gain .054990), 6×6 U=6 −.691217 vs −.693513 (gain .002296), 6×6 U=8 −.559494 vs −.562124 (gain .002630). Ext36 axial operator structure and true full PH constraints applied directly at each finite geometry, exact rational phases and dyadic Gram/residual certificates. All raw rational outputs independently root-replayed identically; exact official metadata, finite totals and prior comparisons verified. Existing AFQMC (stochastic exact label) comparator centers not rigorous ground-energy lower. No deterministic ED result asserted; previously archived PA exact reference cannot transfer to P. Underlying detochenko #346726 PQG/CAR framework credited. No new distinct rows or official lower acceptance.

| QMBL instance | Certified physical lower E/site (t) | QMBL storage total lower E (t) | Method/proof key | Status |
|---|---:|---:|---|---|
| Hubbard/square_16_P_8_2 | -141731/125000 | -283462/15625 | HUB-EXT36-SMALL | ready; direct exact witness |
| Hubbard/square_36_P_18_8 | -279747/500000 | -2517723/125000 | HUB-EXT36-SMALL | ready; direct exact witness |
| Hubbard/square_36_P_18_6 | -691217/1000000 | -6220953/250000 | HUB-EXT36-SMALL | ready; direct exact witness |


## BOSE-33 — weighted nine-site Bose–Hubbard 3×3 patch, seven tighter bounds

[Exact weighted patch proof, independent Python integer checker, regenerated JS proof and frozen witnesses](https://github.com/jjoshua2/open-problems/tree/690977f8a958d8665dde4f8facb67e5cdba273c8/research/certified-bose-hubbard-3x3), archive `690977f8a958d8665dde4f8facb67e5cdba273c8`. Original 3×3 enlargement of BOSE-24. Every local nearest-neighbor bond weighted 1/6 and onsite coefficient U degree/48; translated patches exactly cover physical tori, chemical shifts cancel at fixed unit filling. All 2,948,990 integer occupation rows independently checked, four analytic unbounded occupation tails from one-body row bound −17n/36 and sorted marginal onsite costs, all finite source/geometry cases. Four couplings U/t=16,16.8,17,20 improve seven existing floors by .038–.052 t/site; U/t=8.5 earlier 2×4 retained (no qualified new bound). No Fock occupation cutoff, new distinct rows, variational upper record or official lower-bound acceptance. Geometry and finite physics proved rather than importing a perturbative coefficient.

| QMBL instance | Certified physical lower E/site (t) | QMBL storage total lower E (t) | Method/proof key | Status |
|---|---:|---:|---|---|
| BoseHubbard/square_100_P_b100_U16 | -17/20 | -85 | BOSE-33 | ready; stronger 3×3 weighted patch |
| BoseHubbard/square_64_P_b64_U16.8 | -401/500 | -6416/125 | BOSE-33 | ready; stronger 3×3 weighted patch |
| BoseHubbard/square_144_P_b144_U16.8 | -401/500 | -14436/125 | BOSE-33 | ready; stronger 3×3 weighted patch |
| BoseHubbard/square_256_P_b256_U16.8 | -401/500 | -25664/125 | BOSE-33 | ready; stronger 3×3 weighted patch |
| BoseHubbard/square_400_P_b400_U16.8 | -401/500 | -1604/5 | BOSE-33 | ready; stronger 3×3 weighted patch |
| BoseHubbard/square_64_P_b64_U17 | -79/100 | -1264/25 | BOSE-33 | ready; stronger 3×3 weighted patch |
| BoseHubbard/square_100_P_b100_U20 | -33/50 | -66 | BOSE-33 | ready; stronger 3×3 weighted patch |

## HEG2D-COMPACT-LARGER — 22 further finite square equal-spin improvements

[Full proof method, exact witnesses, shared grid experiment, matched Gaussian controls, 10 size/stretch independent Fraction geometry/norm audits and scalar replays](https://github.com/jjoshua2/open-problems/tree/0f8b39aafd3ac7a9590e636405c8976369fc6435/research/certified-heg2d-compact-larger-square), archive `0f8b39aafd3ac7a9590e636405c8976369fc6435`. All 22 actual periodic Gamma equal-spin square N26/42/58 rows exceed strongest stored prior *and* best Gaussian control in matched radial stretch/tight norm screen; 8/8 N26, 8/8 N42, 6/6 N58, total 26/26 including prior N18. Root independently replayed all 22 exact outward floors identically, official metadata and rational totals/control gains checked. The new shared reciprocal grid evaluator was checked against 24 N18 scalar exact outcomes with identical tight norms. At rs=50, all three strongest prior shell-only rows now improve, including N58 lower −0.021967 versus prior −0.02201134 Ha/e. Minimum gain over matched Gaussian screen 66 microHa/e. Properly projected original compact Coulomb kernel with old 2D-specific 73-mode CAR witness, attributed detochenko #350635 theorem. No new distinct rows or accepted lower category. Further square and triangular geometry work separate.

| QMBL instance | Certified physical lower E/e (Ha) | QMBL storage total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG2D/square_26_P_13_13_0.1 | 8688933/200000 | 112956129/100000 | HEG2D-COMPACT-LARGER | ready; original projected compact Coulomb kernel |
| HEG2D/square_26_P_13_13_0.5 | 323327/1000000 | 4203251/500000 | HEG2D-COMPACT-LARGER | ready; original projected compact Coulomb kernel |
| HEG2D/square_26_P_13_13_1 | -413949/1000000 | -5381337/500000 | HEG2D-COMPACT-LARGER | ready; original projected compact Coulomb kernel |
| HEG2D/square_26_P_13_13_10 | -20407/200000 | -265291/100000 | HEG2D-COMPACT-LARGER | ready; original projected compact Coulomb kernel |
| HEG2D/square_26_P_13_13_20 | -13323/250000 | -173199/125000 | HEG2D-COMPACT-LARGER | ready; original projected compact Coulomb kernel |
| HEG2D/square_26_P_13_13_30 | -9023/250000 | -117299/125000 | HEG2D-COMPACT-LARGER | ready; original projected compact Coulomb kernel |
| HEG2D/square_26_P_13_13_5 | -188239/1000000 | -2447107/500000 | HEG2D-COMPACT-LARGER | ready; original projected compact Coulomb kernel |
| HEG2D/square_26_P_13_13_50 | -5487/250000 | -71331/125000 | HEG2D-COMPACT-LARGER | ready; original projected compact Coulomb kernel |
| HEG2D/square_42_P_21_21_0.1 | 19965409/500000 | 419273589/250000 | HEG2D-COMPACT-LARGER | ready; original projected compact Coulomb kernel |
| HEG2D/square_42_P_21_21_0.5 | 19901/100000 | 417921/50000 | HEG2D-COMPACT-LARGER | ready; original projected compact Coulomb kernel |
| HEG2D/square_42_P_21_21_1 | -55123/125000 | -1157583/62500 | HEG2D-COMPACT-LARGER | ready; original projected compact Coulomb kernel |
| HEG2D/square_42_P_21_21_10 | -25587/250000 | -537327/125000 | HEG2D-COMPACT-LARGER | ready; original projected compact Coulomb kernel |
| HEG2D/square_42_P_21_21_20 | -53377/1000000 | -1120917/500000 | HEG2D-COMPACT-LARGER | ready; original projected compact Coulomb kernel |
| HEG2D/square_42_P_21_21_30 | -1807/50000 | -37947/25000 | HEG2D-COMPACT-LARGER | ready; original projected compact Coulomb kernel |
| HEG2D/square_42_P_21_21_5 | -94543/500000 | -1985403/250000 | HEG2D-COMPACT-LARGER | ready; original projected compact Coulomb kernel |
| HEG2D/square_42_P_21_21_50 | -21963/1000000 | -461223/500000 | HEG2D-COMPACT-LARGER | ready; original projected compact Coulomb kernel |
| HEG2D/square_58_P_29_29_1 | -428823/1000000 | -12435867/500000 | HEG2D-COMPACT-LARGER | ready; original projected compact Coulomb kernel |
| HEG2D/square_58_P_29_29_10 | -3203/31250 | -92887/15625 | HEG2D-COMPACT-LARGER | ready; original projected compact Coulomb kernel |
| HEG2D/square_58_P_29_29_20 | -53417/1000000 | -1549093/500000 | HEG2D-COMPACT-LARGER | ready; original projected compact Coulomb kernel |
| HEG2D/square_58_P_29_29_30 | -36157/1000000 | -1048553/500000 | HEG2D-COMPACT-LARGER | ready; original projected compact Coulomb kernel |
| HEG2D/square_58_P_29_29_5 | -94867/500000 | -2751143/250000 | HEG2D-COMPACT-LARGER | ready; original projected compact Coulomb kernel |
| HEG2D/square_58_P_29_29_50 | -21967/1000000 | -637043/500000 | HEG2D-COMPACT-LARGER | ready; original projected compact Coulomb kernel |

### Dec 24: exact 10×10 periodic Hubbard Fourier extension

[Proof, source, exact witness and independent replay](https://github.com/jjoshua2/open-problems/tree/8418e7a17ceb59d2a73e43867af51289e4db85f1/research/certified-hubbard-pqg-L10). Exact radical phase enclosure for tenth roots of unity, with independent symbolic phase and prior L4 regression controls. Minimal global PQG/local moment variant, 800 CPU iterations, exact raw lower `-120449655034993790290083547216707/99035203142830421991929937920000`; root replay identical. Improves existing finite lower −1.38068 by 0.164449 t/site, closing 77.7% of its gap to listed stochastic AFQMC −1.16908. No new distinct instance or upper score.

| QMBL instance | Certified physical lower E/site | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Hubbard/square_100_P_50_2 | -1216231/1000000 | -1216231/10000 | HUB-PQG-L10 | ready; exact radical certificate |

### Dec 24: remaining equal-spin and first polarized square HEG2D certificates

[Proof, code, independent exact replay and matched controls](https://github.com/jjoshua2/open-problems/tree/d60c058eb00cd5206f0fb32f0938577f8d3635a5/research/certified-heg2d-compact-square-more). All 19 actual finite rows strictly improve historical and matched Gaussian bounds (minimum matched Gaussian gain 43 µHa/e); 13 remaining equal-spin N74/90/114 and six fully polarized N21. Seven spin/size/stretch geometry and strict CAR norm audits, all 19 root exact scalar endpoints and totals reproduced. Correct one-spin normalization, projected compact planar kernel, credited CAR theorem. This completes 39/39 equal-spin square and 6/30 polarized square, 45/69 total. No new distinct instances or accepted lower-bound category.

| QMBL instance | Certified physical lower E/e (Ha) | QMBL storage total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG2D/square_114_P_57_57_1 | -54171/125000 | -3087747/62500 | HEG2D-COMPACT-SQUARE-MORE | ready; original projected compact Coulomb kernel |
| HEG2D/square_114_P_57_57_10 | -102463/1000000 | -5840391/500000 | HEG2D-COMPACT-SQUARE-MORE | ready; original projected compact Coulomb kernel |
| HEG2D/square_114_P_57_57_20 | -13351/250000 | -761007/125000 | HEG2D-COMPACT-SQUARE-MORE | ready; original projected compact Coulomb kernel |
| HEG2D/square_114_P_57_57_30 | -9037/250000 | -515109/125000 | HEG2D-COMPACT-SQUARE-MORE | ready; original projected compact Coulomb kernel |
| HEG2D/square_114_P_57_57_5 | -189889/1000000 | -10823673/500000 | HEG2D-COMPACT-SQUARE-MORE | ready; original projected compact Coulomb kernel |
| HEG2D/square_114_P_57_57_50 | -2197/100000 | -125229/50000 | HEG2D-COMPACT-SQUARE-MORE | ready; original projected compact Coulomb kernel |
| HEG2D/square_21_P_21_0_10 | -96799/1000000 | -2032779/1000000 | HEG2D-COMPACT-SQUARE-MORE | ready; original projected compact Coulomb kernel |
| HEG2D/square_21_P_21_0_20 | -51833/1000000 | -1088493/1000000 | HEG2D-COMPACT-SQUARE-MORE | ready; original projected compact Coulomb kernel |
| HEG2D/square_21_P_21_0_30 | -8853/250000 | -185913/250000 | HEG2D-COMPACT-SQUARE-MORE | ready; original projected compact Coulomb kernel |
| HEG2D/square_21_P_21_0_40 | -841/31250 | -17661/31250 | HEG2D-COMPACT-SQUARE-MORE | ready; original projected compact Coulomb kernel |
| HEG2D/square_21_P_21_0_5 | -42231/250000 | -886851/250000 | HEG2D-COMPACT-SQUARE-MORE | ready; original projected compact Coulomb kernel |
| HEG2D/square_21_P_21_0_75 | -14627/1000000 | -307167/1000000 | HEG2D-COMPACT-SQUARE-MORE | ready; original projected compact Coulomb kernel |
| HEG2D/square_74_P_37_37_1 | -54701/125000 | -2023937/62500 | HEG2D-COMPACT-SQUARE-MORE | ready; original projected compact Coulomb kernel |
| HEG2D/square_74_P_37_37_10 | -51251/500000 | -1896287/250000 | HEG2D-COMPACT-SQUARE-MORE | ready; original projected compact Coulomb kernel |
| HEG2D/square_74_P_37_37_20 | -53409/1000000 | -1976133/500000 | HEG2D-COMPACT-SQUARE-MORE | ready; original projected compact Coulomb kernel |
| HEG2D/square_74_P_37_37_30 | -9037/250000 | -334369/125000 | HEG2D-COMPACT-SQUARE-MORE | ready; original projected compact Coulomb kernel |
| HEG2D/square_74_P_37_37_5 | -189849/1000000 | -7024413/500000 | HEG2D-COMPACT-SQUARE-MORE | ready; original projected compact Coulomb kernel |
| HEG2D/square_74_P_37_37_50 | -10983/500000 | -406371/250000 | HEG2D-COMPACT-SQUARE-MORE | ready; original projected compact Coulomb kernel |
| HEG2D/square_90_P_45_45_30 | -36163/1000000 | -325467/100000 | HEG2D-COMPACT-SQUARE-MORE | ready; original projected compact Coulomb kernel |

### Dec 24: actual triangular finite 2D compact Coulomb proof

[Proof, code, exact witnesses and independent rational geometry/normalization checks](https://github.com/jjoshua2/open-problems/tree/8af9c6723d8ddaf21d7ca59e75df522f5f262c40/research/certified-heg2d-compact-triangular). All four actual fully polarized triangular periodic Gamma instances, N=16/91/169, strictly improve historical exact charge-smearing floor by 209–440 µHa/e. Actual reciprocal squared metric 8π/(sqrt(3)N)·(a²+b²−ab), independent explicit D6 orbit enumeration, exact CAR norm below one, projected compact kernel verified; selected fixed-witness endpoints identical. Direct all-row N16 calibration matched the symmetry-accelerated floor. Retains attributed CAR theorem and earlier 2D radial witness. Historical comparison only; no matched triangular Gaussian CAR comparison, no phase claim, no new distinct instance/accepted lower category.

| QMBL instance | Certified physical lower E/e (Ha) | QMBL storage total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG2D/triangular_16_P_16_0_30 | -35451/1000000 | -35451/62500 | HEG2D-COMPACT-TRIANGULAR | ready; exact triangular geometry |
| HEG2D/triangular_91_P_91_0_30 | -35481/1000000 | -3228771/1000000 | HEG2D-COMPACT-TRIANGULAR | ready; exact triangular geometry |
| HEG2D/triangular_91_P_91_0_40 | -5387/200000 | -490217/200000 | HEG2D-COMPACT-TRIANGULAR | ready; exact triangular geometry |
| HEG2D/triangular_169_P_169_0_30 | -3551/100000 | -600119/100000 | HEG2D-COMPACT-TRIANGULAR | ready; exact triangular geometry |

### Dec 24: 10×10 half-filled Hubbard exact coupling transfer

[Proof, source, selected full witnesses and independent replay](https://github.com/jjoshua2/open-problems/tree/28186a77e92053013456e936fa45e42fcaa348bf/research/certified-hubbard-pqg-L10-couplings). Warm numerical proposal transfer U2→4→6→8, rebuilding exact affine constraints at each coupling; exact lower verification independent of optimizer. All three original finite scores reproduced byte-for-byte by root, closing 71–81% of old gaps to listed AFQMC stochastic estimates; the U2 original separately archived. No claim of upper score or accepted QMBL lower class. Selected witnesses reconstruct from parts; original manifest also inventories intermediate restart data retained by research lane.

| QMBL instance | Certified physical lower E/site | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Hubbard/square_100_P_50_4 | -459747/500000 | -459747/5000 | HUB-PQG-L10-COUPLINGS | ready; exact radical certificate |
| Hubbard/square_100_P_50_6 | -723677/1000000 | -723677/10000 | HUB-PQG-L10-COUPLINGS | ready; exact radical certificate |
| Hubbard/square_100_P_50_8 | -146547/250000 | -146547/2500 | HUB-PQG-L10-COUPLINGS | ready; exact radical certificate |

### Dec 24: first primitive BCC and FCC finite HEG3D lower certificates

[Proof, code, exact metadata/geometry and selected replay](https://github.com/jjoshua2/open-problems/tree/cc5be1058e3d47a21ebc8f3399a67d5ed874f9ea/research/certified-heg3d-compact-bcc-fcc). Twelve previously unregistered finite QMBL rows: eleven fully polarized BCC27 rs=.2–90, one equal-spin FCC54 rs=2. Exact reciprocal parity (BCC even sum, FCC same parity), primitive volume and spin norm audits passed; every selected floor replayed identically, and strictly beats the independent rigorous elementary kinetic minus 0.9/rs lower bound. BCC27 rs≥30 uniform-ball charge outperformed the tested compact mixtures and rescued all low-density rows. No comparison to a preexisting external record, no matched Gaussian noncubic control, no phase claim. Twelve new distinct instances, no accepted QMBL lower category.

| QMBL instance | Certified physical lower E/e (Ha) | QMBL storage total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG3D/bcc_27_P_27_0_0.2 | 5382051/125000 | 145315377/125000 | HEG3D-COMPACT-NONCUBIC | ready; exact primitive geometry |
| HEG3D/bcc_27_P_27_0_0.5 | 734927/125000 | 19843029/125000 | HEG3D-COMPACT-NONCUBIC | ready; exact primitive geometry |
| HEG3D/bcc_27_P_27_0_1 | 1049183/1000000 | 28327941/1000000 | HEG3D-COMPACT-NONCUBIC | ready; exact primitive geometry |
| HEG3D/bcc_27_P_27_0_2 | 1299/25000 | 35073/25000 | HEG3D-COMPACT-NONCUBIC | ready; exact primitive geometry |
| HEG3D/bcc_27_P_27_0_3 | -14363/200000 | -387801/200000 | HEG3D-COMPACT-NONCUBIC | ready; exact primitive geometry |
| HEG3D/bcc_27_P_27_0_5 | -47301/500000 | -1277127/500000 | HEG3D-COMPACT-NONCUBIC | ready; exact primitive geometry |
| HEG3D/bcc_27_P_27_0_10 | -16643/250000 | -449361/250000 | HEG3D-COMPACT-NONCUBIC | ready; exact primitive geometry |
| HEG3D/bcc_27_P_27_0_30 | -13551/500000 | -365877/500000 | HEG3D-COMPACT-NONCUBIC | ready; exact primitive geometry |
| HEG3D/bcc_27_P_27_0_50 | -1053/62500 | -28431/62500 | HEG3D-COMPACT-NONCUBIC | ready; exact primitive geometry |
| HEG3D/bcc_27_P_27_0_70 | -12241/1000000 | -330507/1000000 | HEG3D-COMPACT-NONCUBIC | ready; exact primitive geometry |
| HEG3D/bcc_27_P_27_0_90 | -9613/1000000 | -259551/1000000 | HEG3D-COMPACT-NONCUBIC | ready; exact primitive geometry |
| HEG3D/fcc_54_P_27_27_2 | -4229/62500 | -114183/31250 | HEG3D-COMPACT-NONCUBIC | ready; exact primitive geometry |

### Dec 24: 21 more fully polarized 2D square finite bounds

[Proof, code, independent exact replay and matched controls](https://github.com/jjoshua2/open-problems/tree/57ded812153f57323adae4d6fb89ef6c35bbf074/research/certified-heg2d-compact-polarized-remaining). N37 6/6, N57 5/6, N69 6/6, N113 sparse 4/6. Twenty-one improved historical floors and matched Gaussian controls, root independently reproduced all exact endpoints and metadata. Broad 610s screen timeout preserved, then sparse N113 comparison completed. Three historical stronger cases retained pending separate rescue. This stage completed all 69 actual square screens and tightened 66/69, no new distinct instances or accepted lower category.

| QMBL instance | Certified physical lower E/e (Ha) | QMBL storage total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG2D/square_113_P_113_0_10 | -19417/200000 | -2194121/200000 | HEG2D-COMPACT-POLARIZED-REMAINING | ready; original one-spin projected compact kernel |
| HEG2D/square_113_P_113_0_20 | -5197/100000 | -587261/100000 | HEG2D-COMPACT-POLARIZED-REMAINING | ready; original one-spin projected compact kernel |
| HEG2D/square_113_P_113_0_30 | -8869/250000 | -1002197/250000 | HEG2D-COMPACT-POLARIZED-REMAINING | ready; original one-spin projected compact kernel |
| HEG2D/square_113_P_113_0_40 | -26943/1000000 | -3044559/1000000 | HEG2D-COMPACT-POLARIZED-REMAINING | ready; original one-spin projected compact kernel |
| HEG2D/square_37_P_37_0_10 | -96863/1000000 | -3583931/1000000 | HEG2D-COMPACT-POLARIZED-REMAINING | ready; original one-spin projected compact kernel |
| HEG2D/square_37_P_37_0_20 | -649/12500 | -24013/12500 | HEG2D-COMPACT-POLARIZED-REMAINING | ready; original one-spin projected compact kernel |
| HEG2D/square_37_P_37_0_30 | -35473/1000000 | -1312501/1000000 | HEG2D-COMPACT-POLARIZED-REMAINING | ready; original one-spin projected compact kernel |
| HEG2D/square_37_P_37_0_40 | -13469/500000 | -498353/500000 | HEG2D-COMPACT-POLARIZED-REMAINING | ready; original one-spin projected compact kernel |
| HEG2D/square_37_P_37_0_5 | -84529/500000 | -3127573/500000 | HEG2D-COMPACT-POLARIZED-REMAINING | ready; original one-spin projected compact kernel |
| HEG2D/square_37_P_37_0_75 | -14631/1000000 | -541347/1000000 | HEG2D-COMPACT-POLARIZED-REMAINING | ready; original one-spin projected compact kernel |
| HEG2D/square_57_P_57_0_10 | -48451/500000 | -2761707/500000 | HEG2D-COMPACT-POLARIZED-REMAINING | ready; original one-spin projected compact kernel |
| HEG2D/square_57_P_57_0_20 | -10389/200000 | -592173/200000 | HEG2D-COMPACT-POLARIZED-REMAINING | ready; original one-spin projected compact kernel |
| HEG2D/square_57_P_57_0_30 | -35489/1000000 | -2022873/1000000 | HEG2D-COMPACT-POLARIZED-REMAINING | ready; original one-spin projected compact kernel |
| HEG2D/square_57_P_57_0_40 | -26957/1000000 | -1536549/1000000 | HEG2D-COMPACT-POLARIZED-REMAINING | ready; original one-spin projected compact kernel |
| HEG2D/square_57_P_57_0_5 | -84433/500000 | -4812681/500000 | HEG2D-COMPACT-POLARIZED-REMAINING | ready; original one-spin projected compact kernel |
| HEG2D/square_69_P_69_0_10 | -4851/50000 | -334719/50000 | HEG2D-COMPACT-POLARIZED-REMAINING | ready; original one-spin projected compact kernel |
| HEG2D/square_69_P_69_0_20 | -51899/1000000 | -3581031/1000000 | HEG2D-COMPACT-POLARIZED-REMAINING | ready; original one-spin projected compact kernel |
| HEG2D/square_69_P_69_0_30 | -7087/200000 | -489003/200000 | HEG2D-COMPACT-POLARIZED-REMAINING | ready; original one-spin projected compact kernel |
| HEG2D/square_69_P_69_0_40 | -13457/500000 | -928533/500000 | HEG2D-COMPACT-POLARIZED-REMAINING | ready; original one-spin projected compact kernel |
| HEG2D/square_69_P_69_0_5 | -84701/500000 | -5844369/500000 | HEG2D-COMPACT-POLARIZED-REMAINING | ready; original one-spin projected compact kernel |
| HEG2D/square_69_P_69_0_75 | -457/31250 | -31533/31250 | HEG2D-COMPACT-POLARIZED-REMAINING | ready; original one-spin projected compact kernel |

### Dec 24: all three final 2D square misses rescued

[Proof, code, original 700-digit independent replay and scaled Horner checks](https://github.com/jjoshua2/open-problems/tree/c0b8c295c132df50b237612ae0d8f078951a2194/research/certified-heg2d-compact-square-rescue). N113 rs5 and rs75, N57 rs75 all beat historical floor and matched Gaussian controls. All three root replays with original unscaled checker identical; actual paired CAR normalization independently strictly below one (margin ~2e−9). Finer orbital stretch and rational norm plus scaled argument fixed-point Hankel evaluation; no unsupported timing ratio because b-grid also changed. All **69/69 actual square rows** and **4/4 triangular rows** tightened against historical proofs. Older negative controls remain archived; no accepted lower category.

| QMBL instance | Certified physical lower E/e (Ha) | QMBL storage total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG2D/square_113_P_113_0_5 | -10569/62500 | -1194297/62500 | HEG2D-COMPACT-SQUARE-RESCUE | ready; exact independent 700-digit replay |
| HEG2D/square_113_P_113_0_75 | -117/8000 | -13221/8000 | HEG2D-COMPACT-SQUARE-RESCUE | ready; exact independent 700-digit replay |
| HEG2D/square_57_P_57_0_75 | -14617/1000000 | -833169/1000000 | HEG2D-COMPACT-SQUARE-RESCUE | ready; exact independent 700-digit replay |

### Dec 24: doped periodic 10×10 Hubbard 40+40

[Proof, source, selected full witnesses and independent exact replays](https://github.com/jjoshua2/open-problems/tree/93c3fe2120b81765e2fe91dbe59d2f557c76236f/research/certified-hubbard-pqg-L10-doped). Actual U4 sector 40+40, exact official source blob ee254d136d4715ecbf8b99d0f8d973320ffa7cbd. Minimal PQG −1.183559/site improves preceding −1.338263; added local ext12 moments tighten to −1.159653/site, +0.178610 total and 79.15% of old gap to listed variational −1.11260534702. Both exact raw Fractions independently reproduced byte-for-byte; minimal and ext12 selected full witnesses retained, no upper-score or exact ground-state claim. Same instance, no new distinct count.

| QMBL instance | Certified physical lower E/site | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Hubbard/square_100_P_40_4 | -1183559/1000000 | -1183559/10000 | HUB-PQG-L10-DOPED-MINIMAL | superseded by ext12 |
| Hubbard/square_100_P_40_4 | -1159653/1000000 | -1159653/10000 | HUB-PQG-L10-DOPED-EXT12 | ready; exact radical certificate |

### Dec 24: eleven more finite primitive FCC/BCC lower certificates

[Proof, actual metadata, geometry and independent exact root replay](https://github.com/jjoshua2/open-problems/tree/c031444872fbf9ab3b687f1d059885f1852db45a/research/certified-heg3d-compact-bcc-fcc-more). New finite instances: equal-spin FCC102/178/226 rs2, compact-ball mixtures gain .100306/.101151/.103649 Ha/e over the independent elementary floor; eight BCC64 cases at rs80/90/100/125 both spin sectors, uniform λ=.975 improves all. All 11 root exact endpoints and independent parity/norm/Pauli/elementary comparisons matched. Eleven new distinct instances, not earlier record claims or accepted lower category.

| QMBL instance | Certified physical lower E/e (Ha) | QMBL storage total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG3D/bcc_64_P_32_32_100 | -1091/125000 | -8728/15625 | HEG3D-COMPACT-NONCUBIC-MORE | ready; exact primitive geometry |
| HEG3D/bcc_64_P_32_32_125 | -7021/1000000 | -7021/15625 | HEG3D-COMPACT-NONCUBIC-MORE | ready; exact primitive geometry |
| HEG3D/bcc_64_P_32_32_80 | -10837/1000000 | -10837/15625 | HEG3D-COMPACT-NONCUBIC-MORE | ready; exact primitive geometry |
| HEG3D/bcc_64_P_32_32_90 | -2417/250000 | -9668/15625 | HEG3D-COMPACT-NONCUBIC-MORE | ready; exact primitive geometry |
| HEG3D/bcc_64_P_64_0_100 | -8679/1000000 | -8679/15625 | HEG3D-COMPACT-NONCUBIC-MORE | ready; exact primitive geometry |
| HEG3D/bcc_64_P_64_0_125 | -1747/250000 | -6988/15625 | HEG3D-COMPACT-NONCUBIC-MORE | ready; exact primitive geometry |
| HEG3D/bcc_64_P_64_0_80 | -673/62500 | -10768/15625 | HEG3D-COMPACT-NONCUBIC-MORE | ready; exact primitive geometry |
| HEG3D/bcc_64_P_64_0_90 | -9611/1000000 | -9611/15625 | HEG3D-COMPACT-NONCUBIC-MORE | ready; exact primitive geometry |
| HEG3D/fcc_102_P_51_51_2 | -73513/1000000 | -3749163/500000 | HEG3D-COMPACT-NONCUBIC-MORE | ready; exact primitive geometry |
| HEG3D/fcc_178_P_89_89_2 | -33127/500000 | -2948303/250000 | HEG3D-COMPACT-NONCUBIC-MORE | ready; exact primitive geometry |
| HEG3D/fcc_226_P_113_113_2 | -17561/250000 | -1984393/125000 | HEG3D-COMPACT-NONCUBIC-MORE | ready; exact primitive geometry |

### Dec 24: half-filled L10 ext12 and final Bose 3×3 patch improvement

[Half-filled Hubbard proof and full selected witness](https://github.com/jjoshua2/open-problems/tree/ab592b8d1a6b145ee7fdc3b043ac7d24889f2a28/research/certified-hubbard-pqg-L10-half-ext12): exact U2 lower −1.193117/site, gain .023114 over minimal −1.216231, about 49% of remaining gap to listed stochastic AFQMC −1.16908. Root independent raw fraction replay identical. U4 300-step trial did not beat existing exact lower and is retained as negative, not promoted.

[Final Bose 3×3 orbit certificate](https://github.com/jjoshua2/open-problems/tree/ab592b8d1a6b145ee7fdc3b043ac7d24889f2a28/research/certified-bose-hubbard-3x3-U8p5-orbit): U=8.5 periodic 64-site unit filling, −17/10/site, +.050 over previous −7/4. D4 orbit search and scaled integer positive weights enabled 400,356 representatives. Independent Python verification expanded all 3,124,550 occupation rows; exact integer residual minimum 293527599379200, exact analytic all-higher-sector tail −116640/72000, periodic patch coverage and source metadata pass. Completes 8/8 earlier Bose 3×3 improvements. Targeted rigorous comparator check found no stronger matching Bose floor; not a global literature claim. Listed stochastic variational estimate −1.544668(3) is not a rigorous lower comparator. Both entries already registered, distinct count unchanged.

| QMBL instance | Certified physical lower E/site | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Hubbard/square_100_P_50_2 | -1193117/1000000 | -1193117/10000 | HUB-PQG-L10-HALF-EXT12 | ready; exact radical certificate |
| BoseHubbard/square_64_P_b64_U8.5 | -17/10 | -544/5 | BOSE-3X3-ORBIT-U8P5 | ready; all occupation sectors certified |

### Dec 24: 21 new low-density primitive FCC lower certificates

[Proof, exact official metadata, independent geometry and root replay](https://github.com/jjoshua2/open-problems/tree/86b5faad81026e839a3a8e352fa9e781e20d177f/research/certified-heg3d-fcc-low-density). All 21 previously uncovered finite actual FCC rows for N130/178 equal-spin and N137 fully polarized rs30/40/50/60/70/80/100 strictly improve the independent elementary kinetic minus 0.9/rs floor. Root independently replayed all exact selected values and primitive geometry/norm checks passed. Uniform ball wins across densities, including matched compact-mixture screen at rs30, gains from ~.00125 to .00015 Ha/e. No claim of improving an existing external record or accepted QMBL lower category; 21 new distinct instances.

| QMBL instance | Certified physical lower E/e (Ha) | QMBL storage total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG3D/fcc_130_P_65_65_100 | -8727/1000000 | -113451/100000 | HEG3D-FCC-LOW-DENSITY | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_130_P_65_65_30 | -6887/250000 | -89531/25000 | HEG3D-FCC-LOW-DENSITY | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_130_P_65_65_40 | -4209/200000 | -54717/20000 | HEG3D-FCC-LOW-DENSITY | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_130_P_65_65_50 | -4257/250000 | -55341/25000 | HEG3D-FCC-LOW-DENSITY | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_130_P_65_65_60 | -143/10000 | -1859/1000 | HEG3D-FCC-LOW-DENSITY | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_130_P_65_65_70 | -12329/1000000 | -160277/100000 | HEG3D-FCC-LOW-DENSITY | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_130_P_65_65_80 | -10837/1000000 | -140881/100000 | HEG3D-FCC-LOW-DENSITY | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_137_P_137_0_100 | -347/40000 | -47539/40000 | HEG3D-FCC-LOW-DENSITY | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_137_P_137_0_30 | -6781/250000 | -928997/250000 | HEG3D-FCC-LOW-DENSITY | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_137_P_137_0_40 | -20779/1000000 | -2846723/1000000 | HEG3D-FCC-LOW-DENSITY | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_137_P_137_0_50 | -16847/1000000 | -2308039/1000000 | HEG3D-FCC-LOW-DENSITY | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_137_P_137_0_60 | -3543/250000 | -485391/250000 | HEG3D-FCC-LOW-DENSITY | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_137_P_137_0_70 | -1529/125000 | -209473/125000 | HEG3D-FCC-LOW-DENSITY | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_137_P_137_0_80 | -269/25000 | -36853/25000 | HEG3D-FCC-LOW-DENSITY | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_178_P_89_89_100 | -4363/500000 | -388307/250000 | HEG3D-FCC-LOW-DENSITY | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_178_P_89_89_30 | -27519/1000000 | -2449191/500000 | HEG3D-FCC-LOW-DENSITY | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_178_P_89_89_40 | -21029/1000000 | -1871581/500000 | HEG3D-FCC-LOW-DENSITY | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_178_P_89_89_50 | -17019/1000000 | -1514691/500000 | HEG3D-FCC-LOW-DENSITY | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_178_P_89_89_60 | -1787/125000 | -159043/62500 | HEG3D-FCC-LOW-DENSITY | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_178_P_89_89_70 | -12327/1000000 | -1097103/500000 | HEG3D-FCC-LOW-DENSITY | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_178_P_89_89_80 | -2709/250000 | -241101/125000 | HEG3D-FCC-LOW-DENSITY | ready; exact primitive uniform-ball proof |

### Dec 24: ten cubic uniform-charge refinements and 10×10 half-filled Hubbard U4 continuation

[SC uniform-ball certificates](https://github.com/jjoshua2/open-problems/tree/a978f0128d8b29344f7942abaad17efa9be5d27b/research/certified-heg3d-sc-uniform): 10 strict improvements among 34 previously registered cubic finite instances, all rs20–50. Exact selected replay and independent Fraction norm and geometry audits passed. The 24 missed candidates retain their strongest historical floors. Original 3-mode CAR theorem attributed to detochenko #350635; auxiliary charge kernel, no phase claim.

[U4 continued PQG proof](https://github.com/jjoshua2/open-problems/tree/a978f0128d8b29344f7942abaad17efa9be5d27b/research/certified-hubbard-pqg-L10-U4-ext12): independent exact checker reproduced raw lower −26881090907432633114852689021867/29710560942849126597578981376000 per site, safe −0.904766/site vs previous −0.919494. Source, selected witness, exact proof and numerical controls preserved. No change to distinct instance count.

| QMBL instance | Certified physical lower E/site or E/e | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG3D/sc_7_P_7_0_50 | -3357/200000 | -23499/200000 | HEG3D-SC-UNIFORM | ready; exact selected replay |
| HEG3D/sc_27_P_27_0_50 | -3367/200000 | -90909/200000 | HEG3D-SC-UNIFORM | ready; exact selected replay |
| HEG3D/sc_14_P_7_7_20 | -19873/500000 | -139111/250000 | HEG3D-SC-UNIFORM | ready; exact selected replay |
| HEG3D/sc_14_P_7_7_30 | -27473/1000000 | -192311/500000 | HEG3D-SC-UNIFORM | ready; exact selected replay |
| HEG3D/sc_14_P_7_7_40 | -10491/500000 | -73437/250000 | HEG3D-SC-UNIFORM | ready; exact selected replay |
| HEG3D/sc_54_P_27_27_20 | -399/10000 | -10773/5000 | HEG3D-SC-UNIFORM | ready; exact selected replay |
| HEG3D/sc_66_P_33_33_20 | -3987/100000 | -131571/50000 | HEG3D-SC-UNIFORM | ready; exact selected replay |
| HEG3D/sc_114_P_57_57_20 | -39941/1000000 | -2276637/500000 | HEG3D-SC-UNIFORM | ready; exact selected replay |
| HEG3D/sc_162_P_81_81_20 | -4997/125000 | -404757/62500 | HEG3D-SC-UNIFORM | ready; exact selected replay |
| HEG3D/sc_246_P_123_123_20 | -39931/1000000 | -4911513/500000 | HEG3D-SC-UNIFORM | ready; exact selected replay |
| Hubbard/square_100_P_50_4 | -452383/500000 | -452383/5000 | HUB-PQG-L10-U4-EXT12 | ready; exact radical certificate |

### Dec 24: 21 further primitive FCC lower certificates

[Proof, exact metadata, independent geometry and root replay](https://github.com/jjoshua2/open-problems/tree/897b8892cfc02a29cd54159cc0e191b2d4f79df8/research/certified-heg3d-fcc-low-density-more). N181 and N229 fully polarized and N226 equal-spin, rs30–100. All 21 newly covered, uniform ball beats independently audited elementary kinetic−0.9/rs floor. Root replay matches every exact floor and selected scale. No global literature or leaderboard acceptance claim. Distinct finite coverage grows by 21.

| QMBL instance | Certified physical lower E/e (Ha) | QMBL storage total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG3D/fcc_181_P_181_0_100 | -217/25000 | -39277/25000 | HEG3D-FCC-LOW-DENSITY-MORE | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_181_P_181_0_30 | -6781/250000 | -1227361/250000 | HEG3D-FCC-LOW-DENSITY-MORE | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_181_P_181_0_40 | -20791/1000000 | -3763171/1000000 | HEG3D-FCC-LOW-DENSITY-MORE | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_181_P_181_0_50 | -843/50000 | -152583/50000 | HEG3D-FCC-LOW-DENSITY-MORE | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_181_P_181_0_60 | -7091/500000 | -1283471/500000 | HEG3D-FCC-LOW-DENSITY-MORE | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_181_P_181_0_70 | -12239/1000000 | -2215259/1000000 | HEG3D-FCC-LOW-DENSITY-MORE | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_181_P_181_0_80 | -5383/500000 | -974323/500000 | HEG3D-FCC-LOW-DENSITY-MORE | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_226_P_113_113_100 | -8729/1000000 | -986377/500000 | HEG3D-FCC-LOW-DENSITY-MORE | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_226_P_113_113_30 | -27539/1000000 | -3111907/500000 | HEG3D-FCC-LOW-DENSITY-MORE | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_226_P_113_113_40 | -21039/1000000 | -2377407/500000 | HEG3D-FCC-LOW-DENSITY-MORE | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_226_P_113_113_50 | -8513/500000 | -961969/250000 | HEG3D-FCC-LOW-DENSITY-MORE | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_226_P_113_113_60 | -7151/500000 | -808063/250000 | HEG3D-FCC-LOW-DENSITY-MORE | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_226_P_113_113_70 | -3083/250000 | -348379/125000 | HEG3D-FCC-LOW-DENSITY-MORE | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_226_P_113_113_80 | -271/25000 | -30623/12500 | HEG3D-FCC-LOW-DENSITY-MORE | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_229_P_229_0_100 | -4341/500000 | -994089/500000 | HEG3D-FCC-LOW-DENSITY-MORE | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_229_P_229_0_30 | -27131/1000000 | -6212999/1000000 | HEG3D-FCC-LOW-DENSITY-MORE | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_229_P_229_0_40 | -10397/500000 | -2380913/500000 | HEG3D-FCC-LOW-DENSITY-MORE | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_229_P_229_0_50 | -16867/1000000 | -3862543/1000000 | HEG3D-FCC-LOW-DENSITY-MORE | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_229_P_229_0_60 | -14189/1000000 | -3249281/1000000 | HEG3D-FCC-LOW-DENSITY-MORE | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_229_P_229_0_70 | -2449/200000 | -560821/200000 | HEG3D-FCC-LOW-DENSITY-MORE | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_229_P_229_0_80 | -1077/100000 | -246633/100000 | HEG3D-FCC-LOW-DENSITY-MORE | ready; exact primitive uniform-ball proof |

### Dec 24: 21 partially polarized FCC bounds and density-adaptive two-ball SC refinements

[Partially polarized primitive FCC proof](https://github.com/jjoshua2/open-problems/tree/69178af826749db1268f7ab44144312cf95dd81c/research/certified-heg3d-fcc-partial): actual N140 105+35, N188 141+47, N244 183+61, rs30–100. 21 new rows, all exact selected root replay and separate-spin geometry/norm/elementary Pauli lower comparisons passed. Uniform ball beats prior elementary and matched compact rs30 controls. This adds 21 distinct problems.

[Two-ball finite SC proof](https://github.com/jjoshua2/open-problems/tree/afd88337a388fee72c2d49797b9aab67eefad8b7/research/certified-heg3d-adaptive-two-ball): two positive nested uniform-charge spheres yield 21/21 strict improvements on existing N7/14/19/27 instances across rs4–50. Independent exact charge self/background integral, geometry and strict CAR normalization audits plus fixed selected exact replay all passed. At rs5 polarized cases best inner fraction 1/2 at radius ratio 1/3; rs40–50 inner fraction 1/10 at radius ratio 2/5. Gains include .00615 Ha/e for N27 rs5. This is a bound-kernel optimization rather than a physical phase prediction, with the original CAR theorem credited; no additional distinct problems. Both groups not accepted lower-category scores.

| QMBL instance | Certified physical lower E/e (Ha) | QMBL storage total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG3D/fcc_140_P_105_35_100 | -349/40000 | -2443/2000 | HEG3D-FCC-PARTIAL | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_140_P_105_35_30 | -13761/500000 | -96327/25000 | HEG3D-FCC-PARTIAL | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_140_P_105_35_40 | -2103/100000 | -14721/5000 | HEG3D-FCC-PARTIAL | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_140_P_105_35_50 | -851/50000 | -5957/2500 | HEG3D-FCC-PARTIAL | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_140_P_105_35_60 | -2859/200000 | -20013/10000 | HEG3D-FCC-PARTIAL | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_140_P_105_35_70 | -6163/500000 | -43141/25000 | HEG3D-FCC-PARTIAL | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_140_P_105_35_80 | -5417/500000 | -37919/25000 | HEG3D-FCC-PARTIAL | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_188_P_141_47_100 | -8727/1000000 | -410169/250000 | HEG3D-FCC-PARTIAL | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_188_P_141_47_30 | -1719/62500 | -80793/15625 | HEG3D-FCC-PARTIAL | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_188_P_141_47_40 | -21021/1000000 | -987987/250000 | HEG3D-FCC-PARTIAL | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_188_P_141_47_50 | -8507/500000 | -399829/125000 | HEG3D-FCC-PARTIAL | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_188_P_141_47_60 | -7147/500000 | -335909/125000 | HEG3D-FCC-PARTIAL | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_188_P_141_47_70 | -6163/500000 | -289661/125000 | HEG3D-FCC-PARTIAL | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_188_P_141_47_80 | -2167/200000 | -101849/50000 | HEG3D-FCC-PARTIAL | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_244_P_183_61_100 | -8727/1000000 | -532347/250000 | HEG3D-FCC-PARTIAL | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_244_P_183_61_30 | -13763/500000 | -839543/125000 | HEG3D-FCC-PARTIAL | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_244_P_183_61_40 | -21031/1000000 | -1282891/250000 | HEG3D-FCC-PARTIAL | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_244_P_183_61_50 | -851/50000 | -51911/12500 | HEG3D-FCC-PARTIAL | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_244_P_183_61_60 | -14297/1000000 | -872117/250000 | HEG3D-FCC-PARTIAL | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_244_P_183_61_70 | -1541/125000 | -94001/31250 | HEG3D-FCC-PARTIAL | ready; exact primitive uniform-ball proof |
| HEG3D/fcc_244_P_183_61_80 | -10837/1000000 | -661057/250000 | HEG3D-FCC-PARTIAL | ready; exact primitive uniform-ball proof |
| HEG3D/sc_14_P_7_7_10 | -6963/100000 | -48741/50000 | HEG3D-SC-TWO-BALL | ready; certified two-ball refinement |
| HEG3D/sc_14_P_7_7_15 | -50193/1000000 | -351351/500000 | HEG3D-SC-TWO-BALL | ready; certified two-ball refinement |
| HEG3D/sc_14_P_7_7_20 | -7849/200000 | -54943/100000 | HEG3D-SC-TWO-BALL | ready; certified two-ball refinement |
| HEG3D/sc_14_P_7_7_30 | -6811/250000 | -47677/125000 | HEG3D-SC-TWO-BALL | ready; certified two-ball refinement |
| HEG3D/sc_14_P_7_7_40 | -20873/1000000 | -146111/500000 | HEG3D-SC-TWO-BALL | ready; certified two-ball refinement |
| HEG3D/sc_7_P_7_0_10 | -15923/250000 | -111461/250000 | HEG3D-SC-TWO-BALL | ready; certified two-ball refinement |
| HEG3D/sc_7_P_7_0_20 | -37767/1000000 | -264369/1000000 | HEG3D-SC-TWO-BALL | ready; certified two-ball refinement |
| HEG3D/sc_7_P_7_0_50 | -16687/1000000 | -116809/1000000 | HEG3D-SC-TWO-BALL | ready; certified two-ball refinement |
| HEG3D/sc_27_P_27_0_10 | -32253/500000 | -870831/500000 | HEG3D-SC-TWO-BALL | ready; certified two-ball refinement |
| HEG3D/sc_27_P_27_0_30 | -13331/500000 | -359937/500000 | HEG3D-SC-TWO-BALL | ready; certified two-ball refinement |
| HEG3D/sc_27_P_27_0_50 | -4173/250000 | -112671/250000 | HEG3D-SC-TWO-BALL | ready; certified two-ball refinement |
| HEG3D/sc_14_P_7_7_4 | -14551/125000 | -101857/62500 | HEG3D-SC-TWO-BALL | ready; certified two-ball refinement |
| HEG3D/sc_14_P_7_7_5 | -107399/1000000 | -751793/500000 | HEG3D-SC-TWO-BALL | ready; certified two-ball refinement |
| HEG3D/sc_14_P_7_7_6 | -98253/1000000 | -687771/500000 | HEG3D-SC-TWO-BALL | ready; certified two-ball refinement |
| HEG3D/sc_14_P_7_7_7 | -89341/1000000 | -625387/500000 | HEG3D-SC-TWO-BALL | ready; certified two-ball refinement |
| HEG3D/sc_14_P_7_7_8 | -4093/50000 | -28651/25000 | HEG3D-SC-TWO-BALL | ready; certified two-ball refinement |
| HEG3D/sc_14_P_7_7_9 | -9449/125000 | -66143/62500 | HEG3D-SC-TWO-BALL | ready; certified two-ball refinement |
| HEG3D/sc_7_P_7_0_5 | -8493/100000 | -59451/100000 | HEG3D-SC-TWO-BALL | ready; certified two-ball refinement |
| HEG3D/sc_19_P_19_0_5 | -88971/1000000 | -1690449/1000000 | HEG3D-SC-TWO-BALL | ready; certified two-ball refinement |
| HEG3D/sc_19_P_19_0_10 | -1621/25000 | -30799/25000 | HEG3D-SC-TWO-BALL | ready; certified two-ball refinement |
| HEG3D/sc_27_P_27_0_5 | -88599/1000000 | -2392173/1000000 | HEG3D-SC-TWO-BALL | ready; certified two-ball refinement |

### Dec 24: held-out adaptive two-ball shape transfer

[Transfer proof](https://github.com/jjoshua2/open-problems/tree/80fb16fe6cd3fcd761c0494ee3dd48c9a4e07060/research/certified-heg3d-adaptive-two-ball-transfer): 12/12 strict improvements at previously held-out sizes N54,66,114 (rs4–20), using only fixed shape family learned from small N7/14/19/27 with per-instance b and CAR norm. At rs5 all three sizes prefer r=1/3, mass=1/4, outer=9/10, gains .002351/.002243/.002543 Ha/e. At rs20 all prefer r=2/5, mass=1/10, outer=39/40. Selected exact replays, separate charge integral and strict mode/geometry audits passed. No new distinct instances and no acceptance or physical-phase claim.

| QMBL instance | Certified physical lower E/e (Ha) | QMBL storage total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG3D/sc_54_P_27_27_4 | -59899/500000 | -1617273/250000 | HEG3D-SC-TWO-BALL-TRANSFER | ready; certified held-out size transfer |
| HEG3D/sc_54_P_27_27_5 | -109587/1000000 | -2958849/500000 | HEG3D-SC-TWO-BALL-TRANSFER | ready; certified held-out size transfer |
| HEG3D/sc_54_P_27_27_7.5 | -86409/1000000 | -2333043/500000 | HEG3D-SC-TWO-BALL-TRANSFER | ready; certified held-out size transfer |
| HEG3D/sc_54_P_27_27_10 | -70157/1000000 | -1894239/500000 | HEG3D-SC-TWO-BALL-TRANSFER | ready; certified held-out size transfer |
| HEG3D/sc_54_P_27_27_15 | -25291/500000 | -682857/250000 | HEG3D-SC-TWO-BALL-TRANSFER | ready; certified held-out size transfer |
| HEG3D/sc_54_P_27_27_20 | -19731/500000 | -532737/250000 | HEG3D-SC-TWO-BALL-TRANSFER | ready; certified held-out size transfer |
| HEG3D/sc_66_P_33_33_5 | -3403/31250 | -112299/15625 | HEG3D-SC-TWO-BALL-TRANSFER | ready; certified held-out size transfer |
| HEG3D/sc_66_P_33_33_10 | -70041/1000000 | -2311353/500000 | HEG3D-SC-TWO-BALL-TRANSFER | ready; certified held-out size transfer |
| HEG3D/sc_66_P_33_33_20 | -39429/1000000 | -1301157/500000 | HEG3D-SC-TWO-BALL-TRANSFER | ready; certified held-out size transfer |
| HEG3D/sc_114_P_57_57_5 | -21739/200000 | -1239123/100000 | HEG3D-SC-TWO-BALL-TRANSFER | ready; certified held-out size transfer |
| HEG3D/sc_114_P_57_57_10 | -35053/500000 | -1998021/250000 | HEG3D-SC-TWO-BALL-TRANSFER | ready; certified held-out size transfer |
| HEG3D/sc_114_P_57_57_20 | -19723/500000 | -1124211/250000 | HEG3D-SC-TWO-BALL-TRANSFER | ready; certified held-out size transfer |

### Dec 24: half-filled 10×10 Hubbard U6 continued ext12 certificate

[Exact U6 proof](https://github.com/jjoshua2/open-problems/tree/4820aa792fe78b0190a84a24a2c49ee652c1f731/research/certified-hubbard-pqg-L10-U6-ext12). Warm local primal/dual transfer from U4 and minimal U6; 1,000 iterations and PSD repair; root independent exact replay matched byte-for-byte: raw −208367888761739365353580417141669/297105609428491265975789813760000, safe −0.701327/site, +0.022350 over −0.723677. Closes 34.03% remaining gap to listed stochastic AFQMC −.658 (not another rigorous lower comparator). Full exact selected witness and source archived; no new distinct instance.

| QMBL instance | Certified physical lower E/site | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Hubbard/square_100_P_50_6 | -701327/1000000 | -701327/10000 | HUB-PQG-L10-U6-EXT12 | ready; exact radical certificate |

### Dec 24: direct finite-cell optimization of radial charge weights

[Proof and optimizer archive](https://github.com/jjoshua2/open-problems/tree/7385006fffc80adbb25f567c55e91aea890b26de/research/certified-heg3d-optimized-charge-weights). Precompute signed pure-ball CAR coupling, then for fixed b maximize concave filled-orbital energy minus quadratic Coulomb self and linear background on nonnegative mass simplex. Numerical results proposed only, rational mass and b fixed for exact replay. 29/29 stronger than registered incumbent on N14 equal and N7 polarized through rs0.1–50; repeated selected interval replay and independent exact charge integral, geometry and mode-norm checks passed. N14 rs.1 +.013510 Ha/e, rs2 +.007390, rs3 +.005607. N7 rs1 +.012091. No global optimization claim, new physical phase, new instance, or official lower acceptance.

| QMBL instance | Certified physical lower E/e (Ha) | QMBL storage total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG3D/sc_14_P_7_7_0.1 | 10603011/100000 | 74221077/50000 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |
| HEG3D/sc_14_P_7_7_0.2 | 24992233/1000000 | 174945631/500000 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |
| HEG3D/sc_14_P_7_7_0.3 | 2086839/200000 | 14607873/100000 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |
| HEG3D/sc_14_P_7_7_0.4 | 5490411/1000000 | 38432877/500000 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |
| HEG3D/sc_14_P_7_7_0.5 | 408927/125000 | 2862489/62500 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |
| HEG3D/sc_14_P_7_7_0.6 | 42069/20000 | 294483/10000 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |
| HEG3D/sc_14_P_7_7_0.7 | 710847/500000 | 4975929/250000 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |
| HEG3D/sc_14_P_7_7_0.8 | 993689/1000000 | 6955823/500000 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |
| HEG3D/sc_14_P_7_7_0.9 | 88441/125000 | 619087/62500 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |
| HEG3D/sc_14_P_7_7_1 | 31711/62500 | 221977/31250 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |
| HEG3D/sc_14_P_7_7_2 | -57429/1000000 | -402003/500000 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |
| HEG3D/sc_14_P_7_7_3 | -113559/1000000 | -794913/500000 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |
| HEG3D/sc_14_P_7_7_4 | -22969/200000 | -160783/100000 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |
| HEG3D/sc_14_P_7_7_5 | -106569/1000000 | -745983/500000 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |
| HEG3D/sc_14_P_7_7_6 | -24327/250000 | -170289/125000 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |
| HEG3D/sc_14_P_7_7_7 | -44351/500000 | -310457/250000 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |
| HEG3D/sc_14_P_7_7_8 | -40611/500000 | -284277/250000 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |
| HEG3D/sc_14_P_7_7_9 | -7473/100000 | -52311/50000 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |
| HEG3D/sc_14_P_7_7_10 | -6913/100000 | -48391/50000 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |
| HEG3D/sc_14_P_7_7_15 | -25009/500000 | -175063/250000 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |
| HEG3D/sc_14_P_7_7_20 | -39099/1000000 | -273693/500000 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |
| HEG3D/sc_14_P_7_7_30 | -27199/1000000 | -190393/500000 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |
| HEG3D/sc_14_P_7_7_40 | -20857/1000000 | -145999/500000 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |
| HEG3D/sc_7_P_7_0_1 | 536413/500000 | 3754891/500000 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |
| HEG3D/sc_7_P_7_0_2 | 42967/500000 | 300769/500000 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |
| HEG3D/sc_7_P_7_0_5 | -82787/1000000 | -579509/1000000 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |
| HEG3D/sc_7_P_7_0_10 | -63039/1000000 | -441273/1000000 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |
| HEG3D/sc_7_P_7_0_20 | -18763/500000 | -131341/500000 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |
| HEG3D/sc_7_P_7_0_50 | -1041/62500 | -7287/62500 | HEG3D-SC-OPT-CHARGE | ready; exact optimized positive mixture |

### Dec 24: two-ball transfer to 162 and 246 electrons

[Large held-out transfer](https://github.com/jjoshua2/open-problems/tree/4bf00bfbbd80dddc7d4a4fdeceae7823ee8ab007/research/certified-heg3d-adaptive-two-ball-large), six exact stronger SC balanced-spin bounds at rs5,10,20. Same small-cell-derived shape library and stretch 1; both sizes select the same shape at all three rs. Independent replays and charge, geometry, norm audits pass. Gains at rs5 .002281/.002449 Ha/e. This completes 18/18 held-out size transfer including N54/66/114. No new distinct cases or official lower score.

| QMBL instance | Certified physical lower E/e (Ha) | QMBL storage total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG3D/sc_162_P_81_81_5 | -27379/250000 | -2217699/125000 | HEG3D-SC-TWO-BALL-LARGE | ready; exact large held-out transfer |
| HEG3D/sc_162_P_81_81_10 | -70359/1000000 | -5699079/500000 | HEG3D-SC-TWO-BALL-LARGE | ready; exact large held-out transfer |
| HEG3D/sc_162_P_81_81_20 | -19759/500000 | -1600479/250000 | HEG3D-SC-TWO-BALL-LARGE | ready; exact large held-out transfer |
| HEG3D/sc_246_P_123_123_5 | -108797/1000000 | -13382031/500000 | HEG3D-SC-TWO-BALL-LARGE | ready; exact large held-out transfer |
| HEG3D/sc_246_P_123_123_10 | -70131/1000000 | -8626113/500000 | HEG3D-SC-TWO-BALL-LARGE | ready; exact large held-out transfer |
| HEG3D/sc_246_P_123_123_20 | -39471/1000000 | -4854933/500000 | HEG3D-SC-TWO-BALL-LARGE | ready; exact large held-out transfer |

### Dec 24: half-filled 10×10 Hubbard U8 continued ext12 certificate

[Exact U8 proof](https://github.com/jjoshua2/open-problems/tree/09c09f4a6202afb487b507cde250dcb6afb5fc46/research/certified-hubbard-pqg-L10-U8-ext12). Warm local primal/dual transfer from U6 and minimal U8, 1,000 iterations and PSD repair. Independent exact root replay raw fraction byte-identical −168529842037532377198531347077113/297105609428491265975789813760000, safe −0.567239/site, +0.018949 over previous −0.586188. Closes 31.17% remaining gap to listed stochastic AFQMC −.5254 (not another lower comparator). Full selected proof witness and source archived; no new distinct instance.

| QMBL instance | Certified physical lower E/site | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Hubbard/square_100_P_50_8 | -567239/1000000 | -567239/10000 | HUB-PQG-L10-U8-EXT12 | ready; exact radical certificate |

### Dec 24: transfer of charge-weight optimizer to four larger sizes

[Proofs and proposal profiles](https://github.com/jjoshua2/open-problems/tree/4652fcdfd1c2f77f480cf2d0b036e819390dae88/research/certified-heg3d-optimized-charge-weights-transfer). Same algorithm and radius basis, per-cell reoptimization of weights, b and strict CAR normalization on actual N38/54/66/114 cubic equal-spin cases. All 24 tested historical floors improved, independent exact selected replay and charge/geometry/norm audit passed. At rs2 gains .006236/.006727/.006604/.007402 Ha/e. N114 rs1 gain only 2 µHa/e. These are stronger verified finite lower scores, not new distinct cases, physical phase claims, or official records.

| QMBL instance | Certified physical lower E/e (Ha) | QMBL storage total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG3D/sc_114_P_57_57_0.5 | 3295427/1000000 | 187839339/500000 | HEG3D-SC-OPT-CHARGE-TRANSFER | ready; exact optimized positive mixture |
| HEG3D/sc_114_P_57_57_1 | 515817/1000000 | 29401569/500000 | HEG3D-SC-OPT-CHARGE-TRANSFER | ready; exact optimized positive mixture |
| HEG3D/sc_114_P_57_57_2 | -59897/1000000 | -3414129/500000 | HEG3D-SC-OPT-CHARGE-TRANSFER | ready; exact optimized positive mixture |
| HEG3D/sc_114_P_57_57_5 | -54099/500000 | -3083643/250000 | HEG3D-SC-OPT-CHARGE-TRANSFER | ready; exact optimized positive mixture |
| HEG3D/sc_114_P_57_57_10 | -69863/1000000 | -3982191/500000 | HEG3D-SC-OPT-CHARGE-TRANSFER | ready; exact optimized positive mixture |
| HEG3D/sc_114_P_57_57_20 | -787/20000 | -44859/10000 | HEG3D-SC-OPT-CHARGE-TRANSFER | ready; exact optimized positive mixture |
| HEG3D/sc_38_P_19_19_0.5 | 1522743/500000 | 28932117/250000 | HEG3D-SC-OPT-CHARGE-TRANSFER | ready; exact optimized positive mixture |
| HEG3D/sc_38_P_19_19_1 | 454533/1000000 | 8636127/500000 | HEG3D-SC-OPT-CHARGE-TRANSFER | ready; exact optimized positive mixture |
| HEG3D/sc_38_P_19_19_2 | -71341/1000000 | -1355479/500000 | HEG3D-SC-OPT-CHARGE-TRANSFER | ready; exact optimized positive mixture |
| HEG3D/sc_54_P_27_27_0.5 | 3057677/1000000 | 82557279/500000 | HEG3D-SC-OPT-CHARGE-TRANSFER | ready; exact optimized positive mixture |
| HEG3D/sc_54_P_27_27_1 | 459163/1000000 | 12397401/500000 | HEG3D-SC-OPT-CHARGE-TRANSFER | ready; exact optimized positive mixture |
| HEG3D/sc_54_P_27_27_2 | -34993/500000 | -944811/250000 | HEG3D-SC-OPT-CHARGE-TRANSFER | ready; exact optimized positive mixture |
| HEG3D/sc_54_P_27_27_3 | -119381/1000000 | -3223287/500000 | HEG3D-SC-OPT-CHARGE-TRANSFER | ready; exact optimized positive mixture |
| HEG3D/sc_54_P_27_27_4 | -14783/125000 | -399141/62500 | HEG3D-SC-OPT-CHARGE-TRANSFER | ready; exact optimized positive mixture |
| HEG3D/sc_54_P_27_27_5 | -108973/1000000 | -2942271/500000 | HEG3D-SC-OPT-CHARGE-TRANSFER | ready; exact optimized positive mixture |
| HEG3D/sc_54_P_27_27_7.5 | -17219/200000 | -464913/100000 | HEG3D-SC-OPT-CHARGE-TRANSFER | ready; exact optimized positive mixture |
| HEG3D/sc_54_P_27_27_10 | -69943/1000000 | -1888461/500000 | HEG3D-SC-OPT-CHARGE-TRANSFER | ready; exact optimized positive mixture |
| HEG3D/sc_54_P_27_27_15 | -1009/20000 | -27243/10000 | HEG3D-SC-OPT-CHARGE-TRANSFER | ready; exact optimized positive mixture |
| HEG3D/sc_54_P_27_27_20 | -19687/500000 | -531549/250000 | HEG3D-SC-OPT-CHARGE-TRANSFER | ready; exact optimized positive mixture |
| HEG3D/sc_66_P_33_33_1 | 242669/500000 | 8008077/250000 | HEG3D-SC-OPT-CHARGE-TRANSFER | ready; exact optimized positive mixture |
| HEG3D/sc_66_P_33_33_2 | -64141/1000000 | -2116653/500000 | HEG3D-SC-OPT-CHARGE-TRANSFER | ready; exact optimized positive mixture |
| HEG3D/sc_66_P_33_33_5 | -108373/1000000 | -3576309/500000 | HEG3D-SC-OPT-CHARGE-TRANSFER | ready; exact optimized positive mixture |
| HEG3D/sc_66_P_33_33_10 | -69827/1000000 | -2304291/500000 | HEG3D-SC-OPT-CHARGE-TRANSFER | ready; exact optimized positive mixture |
| HEG3D/sc_66_P_33_33_20 | -39349/1000000 | -1298517/500000 | HEG3D-SC-OPT-CHARGE-TRANSFER | ready; exact optimized positive mixture |

### Dec 24: independently reproduced stronger attributed 8×8 Hubbard frontier

[External proof and root replay](https://github.com/jjoshua2/open-problems/tree/1b11264f600a968b492cabcf9f72cb4452a4897c/research/attributed-hubbard-frontier-346726), detochenko [LeftToSolve #346726](https://github.com/lefttosolve2/open-math-agents/pull/346726), pinned 5d36163b442efaf5cfba1325dac492c232d4a7c1. Actual QMBL matching 8×8 periodic U=8 and 28+28 particle sector. 458 local operators, 724441 functions E_n, 1042 linear equalities; full local 1 CPU 2GiB replay exit0 550s gave outward interval [-0.803511,-0.680608], versus published claim [-0.8036,-0.6806]. This is credited reproduction of original author's roundoff-controlled dual bound, not own discovery, integer-only or Lean proof. Current upstream checker is held on 200KB size (487,699 bytes), not an accepted score. Local reproduction retains the tighter outward printed lower, while older original QMBL proofs remain archived. No new distinct instance.

| QMBL instance | Certified physical lower E/site | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Hubbard/square_64_P_28_8 | -803511/1000000 | -803511/15625 | HUB-PQG-458-ATTRIB | reproduced externally attributed detochenko #346726; roundoff-controlled; not accepted |

## ENT16 — entropy condition on 16 sites for 12 triangular cells (added 2026-12-24 by Claude, thread "Improve triangular magnet ground-state energy")

Tightens 12 existing rows; no new instances. The gaps to the best sampled energies shrink from about 3.6% to 3.1% at J2 = 0 (against TRI-EXT334943) and from 4.9% to 3.6% at J2 = 1/8 (against TRI19). Older rows stay valid. [Pinned code, data and proof](https://github.com/jjoshua2/open-problems/tree/309e4a4be4c5d113e2bc0c498e56fa310512209d/research/triangular-bounds/lower/entropy), commit `309e4a4be4c5d113e2bc0c498e56fa310512209d`.

- **ENT16:** for a ground state averaged over the lattice symmetries, S(c|B) >= 0 when B has no site in common with its image under the half turn about c. This holds exactly on every listed cell (`fits` checks it in integers). With the Hamiltonian it gives a floor through the Gibbs principle and Lieb's concavity theorem, for any stored numbers; the argument is in the folder's README.
- **Replay:** in `lower/entropy/`, `OPENBLAS_NUM_THREADS=4 python floor.py c16_J2_0.npz` or `... c16_J2_0.125.npz` (about 4 minutes, 3 GB, numpy only). The last line starts with `PROVED`. `--cells-only` lists the cells, in seconds.
- **Kind of proof:** double precision with every rounding error bounded (about 1e-8 per site), positivity by Cholesky with Rump's bound. Not exact arithmetic. Values are rounded down.
- **Checks:** both files replayed from an exported copy. `check_full_space.py` repeats the certificate for 10 sites with plain 1024 x 1024 matrices, and `check_average.py` tests the operator on random periodic states. No other agent has replayed it yet.
- **Prior art:** the condition is due to Poulin and Hastings (PRL 106, 080403, 2011) and, in this form, Fawzi, Fawzi and Scalet (J. Math. Phys. 65, 032201, 2024), for infinite lattices. The certificate that needs no converged optimum, and the use on finite cells, are ours as far as we know.
- The same floors hold for the infinite lattice. J1J2/triangular_64_P_0.125 is left at TRI19 while another experiment uses that cell.

| QMBL instance | Certified lower E/site | QMBL storage total lower | Key | Status |
|---|---:|---:|---|---|
| Heisenberg/triangular_108_P | -3553/6250 = -0.56848 S·S | -767448/3125 = -245.58336 (Pauli) | ENT16 | ready |
| Heisenberg/triangular_144_P | -3553/6250 = -0.56848 S·S | -1023264/3125 = -327.44448 (Pauli) | ENT16 | ready |
| Heisenberg/triangular_300_P | -3553/6250 = -0.56848 S·S | -85272/125 = -682.176 (Pauli) | ENT16 | ready |
| Heisenberg/triangular_324_P | -3553/6250 = -0.56848 S·S | -2302344/3125 = -736.75008 (Pauli) | ENT16 | ready |
| Heisenberg/triangular_576_P | -3553/6250 = -0.56848 S·S | -4093056/3125 = -1309.77792 (Pauli) | ENT16 | ready |
| Heisenberg/triangular_900_P | -3553/6250 = -0.56848 S·S | -255816/125 = -2046.528 (Pauli) | ENT16 | ready |
| Heisenberg/triangular_1764_P | -3553/6250 = -0.56848 S·S | -12534984/3125 = -4011.19488 (Pauli) | ENT16 | ready |
| J1J2/triangular_100_P_0.125 | -52843/100000 = -0.52843 S·S | -52843/250 = -211.372 (Pauli) | ENT16 | ready |
| J1J2/triangular_108_P_0.125 | -52843/100000 = -0.52843 S·S | -1426761/6250 = -228.28176 (Pauli) | ENT16 | ready |
| J1J2/triangular_144_P_0.125 | -52843/100000 = -0.52843 S·S | -951174/3125 = -304.37568 (Pauli) | ENT16 | ready |
| J1J2/triangular_196_P_0.125 | -52843/100000 = -0.52843 S·S | -2589307/6250 = -414.28912 (Pauli) | ENT16 | ready |
| J1J2/triangular_400_P_0.125 | -52843/100000 = -0.52843 S·S | -105686/125 = -845.488 (Pauli) | ENT16 | ready |

### Dec 24: 12×12 Hubbard half-filled U4 minimal finite PQG

[Exact L12 proof and packed witness](https://github.com/jjoshua2/open-problems/tree/d2a2cee5d06b621aa8a8998ed4f819911d09de22/research/certified-hubbard-pqg-L12-U4-minimal). Finite P 72+72 U4; new exact twelfth-root phase basis using (1,√3)/2, symbolic and independent hopping checks. 800-step cold minimal relaxation produced −0.972482/site (raw −49927071726074822146835659274639/51339849309243290760616479817728), +.197132 over −1.169614, closes 63.8% of gap to listed stochastic AFQMC −123.95/144 total. Root replay byte-identical; 181.66s, 856MiB-class peak. Lossless dyadic quantized witness stores only symmetric upper triangle; decoded inputs match all quantized integers in original exact checker. Code, phase checks and witness retained; no new distinct instance, no official lower category.

| QMBL instance | Certified physical lower E/site | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Hubbard/square_144_P_72_4 | -486241/500000 | -4376169/31250 | HUB-PQG-L12-U4-MIN | ready; exact twelfth-root certificate |

### Dec 24: all 14 spinless t–V cases and L12 half-filled U6

[Spinless t–V proof and independent audit](https://github.com/jjoshua2/open-problems/tree/81ca5efb887b6bce1d29caba84643b577100e2c4/research/certified-spinless-tv-all-14): all 14 official rows absent before this addition, 11 deterministic ED calibrations and three 8×8 stochastic-comparator lower floors, with V4 CT-QMC comparator unverified explicitly. Hamiltonian physical t=1 nearest hopping + Vnn. Five exact Temple/monotone closed-shell certificates use verified finite free gaps and rational one-body projectors; nine weighted translated patches with exact integer Gram residual PSD in all 87 local sectors. Independent Python reconstruction of projector/gap/variance, CAR parity including seams, local PSD residual, total normalization and all pinned metadata blobs matched Node replay. Near V=.01 the four and six square cases are within .0000432/.0003001 total of listed ED. Weaker strong-coupling floors not near saturation. No accepted lower scores or global literature claim; +14 distinct.

[L12 U6 proof](https://github.com/jjoshua2/open-problems/tree/cfe707684361f92707c2929407b42022123e2cd6/research/certified-hubbard-pqg-L12-U6-minimal): U4 warm same-geometry local dual transfer, 800 steps, exact twelfth-root proof. Safe −.725827/site, raw −9315955107114008270421852315043/12834962327310822690154119954432; +.227027 over −.952854, closes 76.83% of old gap to stochastic AFQMC −94.66/144. Root exact replay byte-identical and lossless packed witness re-quantization verified. No new distinct Hubbard instance.

| QMBL instance | Certified physical lower E/site | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| tV/chain_32_P_16_1 | -9449/16800 | -9449/525 | TV-CAR-CLUSTER | ED calibration |
| tV/chain_32_P_16_2 | -7801/16800 | -7801/525 | TV-CAR-CLUSTER | ED calibration |
| tV/chain_32_P_16_4 | -667/2100 | -5336/525 | TV-CAR-CLUSTER | ED calibration |
| tV/square_16_P_5_0.01 | -172513/230400 | -172513/14400 | TV-TEMPLE | ED calibration |
| tV/square_16_P_5_0.1 | -17003/23040 | -17003/1440 | TV-TEMPLE | ED calibration |
| tV/square_16_P_5_1 | -3687/5200 | -3687/325 | TV-TEMPLE | ED calibration |
| tV/square_16_P_5_10 | -36773/57600 | -36773/3600 | TV-CAR-CLUSTER | ED calibration |
| tV/square_36_P_13_0.01 | -125143/161280 | -125143/4480 | TV-TEMPLE | ED calibration |
| tV/square_36_P_13_0.1 | -439/576 | -439/16 | TV-TEMPLE | ED calibration |
| tV/square_36_P_13_1 | -10811/14400 | -10811/400 | TV-CAR-CLUSTER | ED calibration |
| tV/square_36_P_13_10 | -4151/7200 | -4151/200 | TV-CAR-CLUSTER | ED calibration |
| tV/square_64_P_32_1 | -360823507/576000000 | -360823507/9000000 | TV-CAR-CLUSTER | ready; stochastic comparator |
| tV/square_64_P_32_2 | -277/600 | -2216/75 | TV-CAR-CLUSTER | ready; stochastic comparator |
| tV/square_64_P_32_4 | -3881/14400 | -3881/225 | TV-CAR-CLUSTER | ready; unverified CT-QMC comparator |
| Hubbard/square_144_P_72_6 | -725827/1000000 | -6532443/62500 | HUB-PQG-L12-U6-MIN | ready; exact twelfth-root certificate |

### Dec 24: optimized charge weights, remaining cubic sizes through 246 electrons

[Proof and negative controls](https://github.com/jjoshua2/open-problems/tree/a7719741f52ef284398358b2fca89baaec361157/research/certified-heg3d-optimized-charge-weights-largest). 17/19 strict gains at N19/N27 polarized and N162/N246 equal-spin, exact fixed selected replay twice matched, independent charge and geometry/mode audit passed. N27 polarized rs1 and 2 retained stronger prior floors after multiple stretch controls. N19 rs1 improves .011313 Ha/e; N246 rs5 improves .000480. Same method transfers across spin and system size; no physical phase inference or new distinct case.

| QMBL instance | Certified physical lower E/e (Ha) | QMBL storage total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG3D/sc_162_P_81_81_1 | 47843/100000 | 3875283/50000 | HEG3D-SC-OPT-CHARGE-LARGE | ready; exact optimized positive mixture |
| HEG3D/sc_162_P_81_81_5 | -109041/1000000 | -8832321/500000 | HEG3D-SC-OPT-CHARGE-LARGE | ready; exact optimized positive mixture |
| HEG3D/sc_162_P_81_81_10 | -1096/15625 | -177552/15625 | HEG3D-SC-OPT-CHARGE-LARGE | ready; exact optimized positive mixture |
| HEG3D/sc_162_P_81_81_20 | -39431/1000000 | -3193911/500000 | HEG3D-SC-OPT-CHARGE-LARGE | ready; exact optimized positive mixture |
| HEG3D/sc_19_P_19_0_1 | 246161/250000 | 4677059/250000 | HEG3D-SC-OPT-CHARGE-LARGE | ready; exact optimized positive mixture |
| HEG3D/sc_19_P_19_0_2 | 8143/125000 | 154717/125000 | HEG3D-SC-OPT-CHARGE-LARGE | ready; exact optimized positive mixture |
| HEG3D/sc_19_P_19_0_5 | -86783/1000000 | -1648877/1000000 | HEG3D-SC-OPT-CHARGE-LARGE | ready; exact optimized positive mixture |
| HEG3D/sc_19_P_19_0_10 | -32181/500000 | -611439/500000 | HEG3D-SC-OPT-CHARGE-LARGE | ready; exact optimized positive mixture |
| HEG3D/sc_19_P_19_0_20 | -18949/500000 | -360031/500000 | HEG3D-SC-OPT-CHARGE-LARGE | ready; exact optimized positive mixture |
| HEG3D/sc_246_P_123_123_1 | 508797/1000000 | 62582031/500000 | HEG3D-SC-OPT-CHARGE-LARGE | ready; exact optimized positive mixture |
| HEG3D/sc_246_P_123_123_5 | -108317/1000000 | -13322991/500000 | HEG3D-SC-OPT-CHARGE-LARGE | ready; exact optimized positive mixture |
| HEG3D/sc_246_P_123_123_10 | -69913/1000000 | -8599299/500000 | HEG3D-SC-OPT-CHARGE-LARGE | ready; exact optimized positive mixture |
| HEG3D/sc_246_P_123_123_20 | -39389/1000000 | -4844847/500000 | HEG3D-SC-OPT-CHARGE-LARGE | ready; exact optimized positive mixture |
| HEG3D/sc_27_P_27_0_5 | -86563/1000000 | -2337201/1000000 | HEG3D-SC-OPT-CHARGE-LARGE | ready; exact optimized positive mixture |
| HEG3D/sc_27_P_27_0_10 | -12779/200000 | -345033/200000 | HEG3D-SC-OPT-CHARGE-LARGE | ready; exact optimized positive mixture |
| HEG3D/sc_27_P_27_0_30 | -26557/1000000 | -717039/1000000 | HEG3D-SC-OPT-CHARGE-LARGE | ready; exact optimized positive mixture |
| HEG3D/sc_27_P_27_0_50 | -8329/500000 | -224883/500000 | HEG3D-SC-OPT-CHARGE-LARGE | ready; exact optimized positive mixture |

### Dec 24: 12×12 Hubbard half-filled U8 warm minimal finite PQG

[Exact L12 U8 packed proof](https://github.com/jjoshua2/open-problems/tree/4275768288e5b8750bf81852ab2b7b3b442bcf31/research/certified-hubbard-pqg-L12-U8-minimal). Same-geometry U6 transfer, 800 steps, exact twelfth-root proof. Safe −0.586980/site, raw −60270854651715385658797516255259/102679698618486581521232959635456; +0.149113333 from prior −.736093333; closes 70.5% gap to listed AFQMC −75.54/144 total. Packed input all ten dyadic checker arrays equal; root independent replay on decoded packed input byte-identical. No new distinct case or accepted lower result.

| QMBL instance | Certified physical lower E/site | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Hubbard/square_144_P_72_8 | -29349/50000 | -264141/3125 | HUB-PQG-L12-U8-MIN | ready; exact twelfth-root certificate |

### Dec 24: weighted 4×3 and 4×4 spinless t–V plaquette improvements

[Verified proofs and exact replay](https://github.com/jjoshua2/open-problems/tree/c5230d1552ee9e4ba95d27718a79b0cbdd1a6316/research/certified-spinless-tv-weighted-4x4). Weighted centered local CAR patch, exact periodic 8×8 bond and particle identity, projected signed reflection blocks and particle-hole symmetry, exact Gram PSD with integer margin. First 4×3 certificates superseded by 4×4 (16 sites, projected block max 3270); root full independent replay reproduced all three exact thresholds and selected total bounds, closing 57.93%, 74.89%, 83.35% of original gap to verified listed variational energies for V/t=1,2,4. V4 uses verified DMRG comparator. All historical mid-patch results, excluded numeric failures and test evidence archived. No new distinct cases or accepted lower record.

| QMBL instance | Certified physical lower E/site | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| tV/square_64_P_32_1 | -10395654637/17408000000 | -10395654637/272000000 | TV-WEIGHTED-4X3 | historical exact certificate; superseded |
| tV/square_64_P_32_2 | -1236747/3400000 | -1236747/53125 | TV-WEIGHTED-4X3 | historical exact certificate; superseded |
| tV/square_64_P_32_4 | -164567/850000 | -658268/53125 | TV-WEIGHTED-4X3 | historical exact certificate; superseded |
| tV/square_64_P_32_1 | -2541499086547/4800000000000 | -2541499086547/75000000000 | TV-WEIGHTED-4X4 | ready; independently replayed exact Gram certificate |
| tV/square_64_P_32_2 | -1603097/4800000 | -1603097/75000 | TV-WEIGHTED-4X4 | ready; independently replayed exact Gram certificate |
| tV/square_64_P_32_4 | -71337/400000 | -71337/6250 | TV-WEIGHTED-4X4 | ready; independently replayed exact Gram certificate |

### Dec 24: optimized positive charge weights on BCC and FCC cells

[Proof and replay package](https://github.com/jjoshua2/open-problems/tree/2bbe0624b2e33cf07e3c101f7950eb2f69e9391e/research/certified-heg3d-optimized-charge-weights-noncubic). All 20 selected finite bounds improve the live registry floors. Two exact selected replays match; independently audited positive charge integrals, normalization, geometry and mode tails. BCC27 polarized rs=.2 improves .211413 Ha/e, rs1 improves .042283; FCC54 and FCC102 rs2 improve .009512 and .007553; all seven partially polarized FCC140 densities improve. No new distinct cases or accepted lower record.

| QMBL instance | Certified physical lower E/e (Ha) | QMBL storage total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG3D/bcc_27_P_27_0_0.2 | 43267821/1000000 | 1168231167/1000000 | HEG3D-NONCUBIC-OPT-CHARGE | ready; independently replayed exact positive mixture |
| HEG3D/bcc_27_P_27_0_0.5 | 2981991/500000 | 80513757/500000 | HEG3D-NONCUBIC-OPT-CHARGE | ready; independently replayed exact positive mixture |
| HEG3D/bcc_27_P_27_0_1 | 545733/500000 | 14734791/500000 | HEG3D-NONCUBIC-OPT-CHARGE | ready; independently replayed exact positive mixture |
| HEG3D/bcc_27_P_27_0_2 | 36551/500000 | 986877/500000 | HEG3D-NONCUBIC-OPT-CHARGE | ready; independently replayed exact positive mixture |
| HEG3D/bcc_27_P_27_0_3 | -11259/200000 | -303993/200000 | HEG3D-NONCUBIC-OPT-CHARGE | ready; independently replayed exact positive mixture |
| HEG3D/bcc_27_P_27_0_5 | -85669/1000000 | -2313063/1000000 | HEG3D-NONCUBIC-OPT-CHARGE | ready; independently replayed exact positive mixture |
| HEG3D/bcc_27_P_27_0_10 | -63909/1000000 | -1725543/1000000 | HEG3D-NONCUBIC-OPT-CHARGE | ready; independently replayed exact positive mixture |
| HEG3D/bcc_27_P_27_0_30 | -26569/1000000 | -717363/1000000 | HEG3D-NONCUBIC-OPT-CHARGE | ready; independently replayed exact positive mixture |
| HEG3D/bcc_27_P_27_0_50 | -16681/1000000 | -450387/1000000 | HEG3D-NONCUBIC-OPT-CHARGE | ready; independently replayed exact positive mixture |
| HEG3D/bcc_27_P_27_0_70 | -3039/250000 | -82053/250000 | HEG3D-NONCUBIC-OPT-CHARGE | ready; independently replayed exact positive mixture |
| HEG3D/bcc_27_P_27_0_90 | -2391/250000 | -64557/250000 | HEG3D-NONCUBIC-OPT-CHARGE | ready; independently replayed exact positive mixture |
| HEG3D/fcc_102_P_51_51_2 | -1649/25000 | -84099/12500 | HEG3D-NONCUBIC-OPT-CHARGE | ready; independently replayed exact positive mixture |
| HEG3D/fcc_140_P_105_35_30 | -6831/250000 | -47817/12500 | HEG3D-NONCUBIC-OPT-CHARGE | ready; independently replayed exact positive mixture |
| HEG3D/fcc_140_P_105_35_40 | -5231/250000 | -36617/12500 | HEG3D-NONCUBIC-OPT-CHARGE | ready; independently replayed exact positive mixture |
| HEG3D/fcc_140_P_105_35_50 | -16957/1000000 | -118699/50000 | HEG3D-NONCUBIC-OPT-CHARGE | ready; independently replayed exact positive mixture |
| HEG3D/fcc_140_P_105_35_60 | -891/62500 | -6237/3125 | HEG3D-NONCUBIC-OPT-CHARGE | ready; independently replayed exact positive mixture |
| HEG3D/fcc_140_P_105_35_70 | -12299/1000000 | -86093/50000 | HEG3D-NONCUBIC-OPT-CHARGE | ready; independently replayed exact positive mixture |
| HEG3D/fcc_140_P_105_35_80 | -2163/200000 | -15141/10000 | HEG3D-NONCUBIC-OPT-CHARGE | ready; independently replayed exact positive mixture |
| HEG3D/fcc_140_P_105_35_100 | -4357/500000 | -30499/25000 | HEG3D-NONCUBIC-OPT-CHARGE | ready; independently replayed exact positive mixture |
| HEG3D/fcc_54_P_27_27_2 | -7269/125000 | -196263/62500 | HEG3D-NONCUBIC-OPT-CHARGE | ready; independently replayed exact positive mixture |

### Dec 24: 12×12 Hubbard half-filled U2 warm minimal finite PQG

[Exact packed witness and proof](https://github.com/jjoshua2/open-problems/tree/9e031649fef6297523388e751e85c00bad4c4c39/research/certified-hubbard-pqg-L12-U2-minimal). Safe lower −1.211631/site, raw −15551230542377827997314204568665/12834962327310822690154119954432. Improvement +0.174743/site, closing 81.46% of gap to listed stochastic AFQMC −168.749/144. Same-geometry warm start, 400-step checkpoint; 800-step attempt timed out and is not claimed. Root independent exact decoded packed replay byte-identical. All four couplings now covered; no new distinct case or accepted lower record.

| QMBL instance | Certified physical lower E/site | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Hubbard/square_144_P_72_2 | -1211631/1000000 | -10904679/62500 | HUB-PQG-L12-U2-MIN | ready; exact twelfth-root certificate |

### Dec 24: 2D optimized positive charge mixtures, first square and triangular sweep

[32 square proof package](https://github.com/jjoshua2/open-problems/tree/115d94e670f8cc5f445614f3caa33770cadde848/research/certified-heg2d-optimized-charge-weights-square-initial) and [four triangular proof package](https://github.com/jjoshua2/open-problems/tree/6f20d1da6dd1d1a8d245d8bfeba7bce48591347b/research/certified-heg2d-optimized-charge-weights-triangular). All 36 improve the live finite floors. Original positive ball weight optimization adapted to correctly projected planar Coulomb Fourier coefficient and first (not second) distance moment background. Prior 73-mode CAR theorem and orbital witness credited. Fixed selected rational candidates independently replayed twice, exact paired norm/geometry and angular-integral moment checks. A changing-mixture cache issue detected in early replay and discarded; no stale-cache claim. N42 rs=.1 +.078208 Ha/e, N26 +.067638, N18 +.063511; N26 rs1 warm-start from prior exact shape rescues initial miss (+.004671). All four triangular rows improve including N169. No accepted lower-bound record or new distinct instance.

| QMBL instance | Certified physical lower E/e (Ha) | QMBL storage total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG2D/square_18_P_9_9_0.1 | 38054647/1000000 | 342491823/500000 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_18_P_9_9_0.5 | 138487/1000000 | 1246383/500000 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_18_P_9_9_1 | -55851/125000 | -502659/62500 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_18_P_9_9_2 | -183839/500000 | -1654551/250000 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_26_P_13_13_0.1 | 43512303/1000000 | 565659939/500000 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_26_P_13_13_0.5 | 1043/3125 | 27118/3125 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_26_P_13_13_5 | -9309/50000 | -121017/25000 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_26_P_13_13_10 | -6303/62500 | -81939/31250 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_26_P_13_13_20 | -3289/62500 | -42757/31250 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_26_P_13_13_30 | -891/25000 | -11583/12500 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_26_P_13_13_50 | -10837/500000 | -140881/250000 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_37_P_37_0_5 | -8369/50000 | -309653/50000 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_37_P_37_0_10 | -19123/200000 | -707551/200000 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_37_P_37_0_20 | -1601/31250 | -59237/31250 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_37_P_37_0_30 | -35003/1000000 | -1295111/1000000 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_37_P_37_0_40 | -26579/1000000 | -983423/1000000 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_37_P_37_0_75 | -361/25000 | -13357/25000 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_42_P_21_21_5 | -93637/500000 | -1966377/250000 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_42_P_21_21_10 | -25287/250000 | -531027/125000 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_42_P_21_21_20 | -52713/1000000 | -1106973/500000 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_42_P_21_21_30 | -7137/200000 | -149877/100000 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_42_P_21_21_50 | -2169/100000 | -45549/50000 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_58_P_29_29_5 | -187413/1000000 | -5434977/500000 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_58_P_29_29_10 | -101299/1000000 | -2937671/500000 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_58_P_29_29_20 | -52753/1000000 | -1529837/500000 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_58_P_29_29_30 | -35701/1000000 | -1035329/500000 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_58_P_29_29_50 | -2169/100000 | -62901/50000 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_42_P_21_21_0.1 | 20004513/500000 | 420094773/250000 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_42_P_21_21_0.5 | 42333/200000 | 888993/100000 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_42_P_21_21_1 | -27277/62500 | -572817/31250 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_58_P_29_29_1 | -84841/200000 | -2460389/100000 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/square_26_P_13_13_1 | -204639/500000 | -2660307/250000 | HEG2D-OPT-CHARGE-SQ-INITIAL | ready; exact paired norm and independent replay |
| HEG2D/triangular_16_P_16_0_30 | -34957/1000000 | -34957/62500 | HEG2D-OPT-CHARGE-TRI | ready; exact paired norm and independent replay |
| HEG2D/triangular_91_P_91_0_30 | -4373/125000 | -397943/125000 | HEG2D-OPT-CHARGE-TRI | ready; exact paired norm and independent replay |
| HEG2D/triangular_169_P_169_0_30 | -4377/125000 | -739713/125000 | HEG2D-OPT-CHARGE-TRI | ready; exact paired norm and independent replay |
| HEG2D/triangular_91_P_91_0_40 | -2657/100000 | -241787/100000 | HEG2D-OPT-CHARGE-TRI | ready; exact paired norm and independent replay |

### Dec 24: completed optimized planar positive charge-mixture sweep

[Remaining 37 square proofs and held-out shape transfer](https://github.com/jjoshua2/open-problems/tree/0893c0b6541bff3af2716f68e3ea9bb0e24a03e6/research/certified-heg2d-optimized-charge-weights-square-remaining). All 37 remaining selected square cases improve the live floor, twice independently replayed exact endpoints and verified rational paired norms/geometry. Together with prior section, 69/69 square and 4/4 triangular = 73/73 improved, no additional distinct cases. N114 equal-spin rs1 +.004644 Ha/e; N74 rs1 +.004575; N69 polarized rs5 +.001929. Held-out charge shape transfer chooses smallest cell at each density, refits only scalar b on each larger cell with its existing orbital stretch and norm: 54/58 numerical improvements, median 98.26% retained; seven selected positive exact transfers all improve prior; three exactly match fully refitted floors. High-density failures retained. These are auxiliary proof parameters, not physical electron density or phase conclusions. No accepted lower record.

| QMBL instance | Certified physical lower E/e (Ha) | QMBL storage total lower E (Ha) | Method/proof key | Status |
|---|---:|---:|---|---|
| HEG2D/square_21_P_21_0_5 | -83557/500000 | -1754697/500000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_21_P_21_0_10 | -2389/25000 | -50169/25000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_21_P_21_0_20 | -51137/1000000 | -1073877/1000000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_21_P_21_0_30 | -8733/250000 | -183393/250000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_21_P_21_0_40 | -13271/500000 | -278691/500000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_21_P_21_0_75 | -14433/1000000 | -303093/1000000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_57_P_57_0_5 | -167109/1000000 | -9525213/1000000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_57_P_57_0_10 | -95689/1000000 | -5454273/1000000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_57_P_57_0_20 | -2051/40000 | -116907/40000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_57_P_57_0_30 | -34999/1000000 | -1994943/1000000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_57_P_57_0_40 | -26563/1000000 | -1514091/1000000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_57_P_57_0_75 | -577/40000 | -32889/40000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_69_P_69_0_5 | -167473/1000000 | -11555637/1000000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_69_P_69_0_10 | -9581/100000 | -661089/100000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_69_P_69_0_20 | -25611/500000 | -1767159/500000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_69_P_69_0_30 | -3497/100000 | -241293/100000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_69_P_69_0_40 | -26557/1000000 | -1832433/1000000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_69_P_69_0_75 | -14433/1000000 | -995877/1000000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_74_P_37_37_5 | -37561/200000 | -1389757/100000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_74_P_37_37_20 | -52757/1000000 | -1952009/500000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_74_P_37_37_10 | -10129/100000 | -374773/50000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_74_P_37_37_30 | -8923/250000 | -330151/125000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_74_P_37_37_1 | -433033/1000000 | -16022221/500000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_74_P_37_37_50 | -21691/1000000 | -802567/500000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_90_P_45_45_30 | -3571/100000 | -32139/10000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_113_P_113_0_5 | -167379/1000000 | -18913827/1000000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_113_P_113_0_10 | -47899/500000 | -5412587/500000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_113_P_113_0_20 | -25641/500000 | -2897433/500000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_113_P_113_0_30 | -3501/100000 | -395613/100000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_113_P_113_0_40 | -13289/500000 | -1501657/500000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_114_P_57_57_5 | -187867/1000000 | -10708419/500000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_113_P_113_0_75 | -7217/500000 | -815521/500000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_114_P_57_57_10 | -101269/1000000 | -5772333/500000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_114_P_57_57_20 | -52743/1000000 | -3006351/500000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_114_P_57_57_30 | -35693/1000000 | -2034501/500000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_114_P_57_57_50 | -4339/200000 | -247323/100000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |
| HEG2D/square_114_P_57_57_1 | -107181/250000 | -6109317/125000 | HEG2D-OPT-CHARGE-SQ-REMAIN | ready; exact paired norm and independent replay |

### Dec 24: first certified lower-bound coverage of all Hubbard–Holstein chains

[43 finite completion-square and five-site exact cluster proofs](https://github.com/jjoshua2/open-problems/tree/8f29b208d314b7bc58e2d7e1ee8e0808180c23c4/research/certified-hubbard-holstein-five-site). All official metadata SHA/parameters checked. Full oscillator space, no phonon truncation: complete local square, drop nonnegative square, effective electronic Hubbard U_eff=U−2g²/ω and appropriate constant, exact attractive particle–hole shift; weighted five-site patches and exact free kinetic residual on actual open/antiperiodic chain. 396 reduced Node integer Gram checks and independent 1080 full-sector signed-CAR Python checks, same 43 raw rational energies and rounded floors. Gains .067317–.705310 t/site over simple completion-square/free-plus-onsite floor. The 8-site lower −11.875152 total complements separately certified trial upper −10.43703214. No claim DMET is rigorous upper, no phase inference, no accepted lower record. 43 new distinct IDs.

| QMBL instance | Certified physical lower E/site | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| HubbardHolstein/chain_32_A_e32_U0.025_w0.5_g0.353553 | -1694549/1000000 | -1694549/31250 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_32_A_e32_U0.025_w0.5_g0.524404 | -2198933/1000000 | -2198933/31250 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_32_A_e32_U0.025_w0.5_g0.612372 | -2534477/1000000 | -2534477/31250 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_32_A_e32_U0.4_w0.5_g0.5 | -198441/100000 | -198441/3125 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_32_A_e32_U0.4_w0.5_g0.612372 | -2407143/1000000 | -2407143/31250 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_32_A_e32_U0.8_w0.5_g0.591608 | -218441/100000 | -218441/3125 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_32_A_e32_U1.6_w0.5_g0.353553 | -1357143/1000000 | -1357143/31250 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_32_A_e32_U1_w5_g2.23607 | -2622033/1000000 | -2622033/31250 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_32_A_e32_U1_w5_g3.16228 | -4318063/1000000 | -4318063/31250 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_32_A_e32_U1_w5_g4 | -6472249/1000000 | -6472249/31250 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_32_A_e32_U2_w5_g3.16228 | -3965891/1000000 | -3965891/31250 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_32_A_e32_U2_w5_g3.4641 | -1161331/250000 | -2322662/15625 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_32_A_e32_U4_w5_g3.87298 | -4965891/1000000 | -4965891/31250 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_32_A_e32_U5_w5_g2.23607 | -1818077/1000000 | -1818077/31250 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_32_O_e32_U0.025_w0.5_g0.353553 | -208901/125000 | -835604/15625 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_32_O_e32_U0.025_w0.5_g0.524404 | -2177007/1000000 | -2177007/31250 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_32_O_e32_U0.025_w0.5_g0.612372 | -2513677/1000000 | -2513677/31250 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_32_O_e32_U0.4_w0.5_g0.5 | -245179/125000 | -980716/15625 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_32_O_e32_U0.4_w0.5_g0.612372 | -298161/125000 | -1192644/15625 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_32_O_e32_U0.8_w0.5_g0.591608 | -270179/125000 | -1080716/15625 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_32_O_e32_U1.6_w0.5_g0.353553 | -166911/125000 | -667644/15625 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_32_O_e32_U1_w5_g2.23607 | -1300081/500000 | -1300081/15625 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_32_O_e32_U1_w5_g3.16228 | -1075251/250000 | -2150502/15625 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_32_O_e32_U1_w5_g4 | -1615037/250000 | -3230074/15625 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_32_O_e32_U2_w5_g3.16228 | -123323/31250 | -1973168/15625 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_32_O_e32_U2_w5_g3.4641 | -1156937/250000 | -2313874/15625 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_32_O_e32_U4_w5_g3.87298 | -154573/31250 | -2473168/15625 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_32_O_e32_U5_w5_g2.23607 | -900509/500000 | -900509/15625 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_504_A_e504_U0.025_w0.5_g0.353553 | -1693223/1000000 | -106673049/125000 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_504_A_e504_U0.025_w0.5_g0.524404 | -2198117/1000000 | -138481371/125000 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_504_A_e504_U0.025_w0.5_g0.612372 | -2533661/1000000 | -159620643/125000 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_504_A_e504_U0.4_w0.5_g0.5 | -495771/250000 | -31233573/31250 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_504_A_e504_U0.4_w0.5_g0.612372 | -2406327/1000000 | -151598601/125000 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_504_A_e504_U0.8_w0.5_g0.591608 | -545771/250000 | -34383573/31250 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_504_A_e504_U1.6_w0.5_g0.353553 | -1356327/1000000 | -85448601/125000 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_504_A_e504_U1_w5_g2.23607 | -2620707/1000000 | -165104541/125000 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_504_A_e504_U1_w5_g3.16228 | -4318063/1000000 | -272037969/125000 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_504_A_e504_U1_w5_g4 | -6472249/1000000 | -407751687/125000 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_504_A_e504_U2_w5_g3.16228 | -3965483/1000000 | -249825429/125000 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_504_A_e504_U2_w5_g3.4641 | -1161331/250000 | -73163853/31250 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_504_A_e504_U4_w5_g3.87298 | -4965483/1000000 | -312825429/125000 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_504_A_e504_U5_w5_g2.23607 | -1818077/1000000 | -114538851/125000 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |
| HubbardHolstein/chain_8_O_e8_U8_w0.25_g0.5 | -742197/500000 | -742197/62500 | HH-COMPLETE-SQUARE-5 | ready; full oscillator space, exact independently checked |

### Dec 24: stronger six- and seven-site electronic Hubbard–Holstein patches

[Proof and negative controls](https://github.com/jjoshua2/open-problems/tree/746f9db1f524c0623fe3b325e3070d31a1a900d2/research/certified-hubbard-holstein-seven-site). Six-site 22/43 improved; seven-site 43/43 improved over the five-site floor and dominates all selected six-site witnesses. Independent generic signed CAR construction and exact bounded Gram arithmetic verified 490 representative six-site and 828 seven-site sector residuals, matching exact raw/site/total fractions. All overflow/row-sum bounds and deliberate rounding slack verified, negative attempts archived. Seven-site gains .011597–.037011 t/site over five-site. Full untruncated phonon space, no new distinct case or accepted lower record.

| QMBL instance | Certified physical lower E/site | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| HubbardHolstein/chain_8_O_e8_U8_w0.25_g0.5 | -367459/250000 | -367459/31250 | HH-COMPLETE-SQUARE-6 | historical exact; superseded |
| HubbardHolstein/chain_32_A_e32_U0.025_w0.5_g0.353553 | -1691209/1000000 | -1691209/31250 | HH-COMPLETE-SQUARE-6 | historical exact; superseded |
| HubbardHolstein/chain_32_A_e32_U0.025_w0.5_g0.524404 | -87951/40000 | -87951/1250 | HH-COMPLETE-SQUARE-6 | historical exact; superseded |
| HubbardHolstein/chain_32_A_e32_U0.4_w0.5_g0.5 | -247977/125000 | -991908/15625 | HH-COMPLETE-SQUARE-6 | historical exact; superseded |
| HubbardHolstein/chain_32_A_e32_U0.8_w0.5_g0.591608 | -272977/125000 | -1091908/15625 | HH-COMPLETE-SQUARE-6 | historical exact; superseded |
| HubbardHolstein/chain_32_A_e32_U1_w5_g4 | -6468419/1000000 | -6468419/31250 | HH-COMPLETE-SQUARE-6 | historical exact; superseded |
| HubbardHolstein/chain_32_O_e32_U0.025_w0.5_g0.353553 | -104217/62500 | -833736/15625 | HH-COMPLETE-SQUARE-6 | historical exact; superseded |
| HubbardHolstein/chain_32_O_e32_U0.025_w0.5_g0.524404 | -135953/62500 | -1087624/15625 | HH-COMPLETE-SQUARE-6 | historical exact; superseded |
| HubbardHolstein/chain_32_O_e32_U0.4_w0.5_g0.5 | -7839/4000 | -7839/125 | HH-COMPLETE-SQUARE-6 | historical exact; superseded |
| HubbardHolstein/chain_32_O_e32_U0.4_w0.5_g0.612372 | -2384153/1000000 | -2384153/31250 | HH-COMPLETE-SQUARE-6 | historical exact; superseded |
| HubbardHolstein/chain_32_O_e32_U0.8_w0.5_g0.591608 | -8639/4000 | -8639/125 | HH-COMPLETE-SQUARE-6 | historical exact; superseded |
| HubbardHolstein/chain_32_O_e32_U1.6_w0.5_g0.353553 | -1334153/1000000 | -1334153/31250 | HH-COMPLETE-SQUARE-6 | historical exact; superseded |
| HubbardHolstein/chain_32_O_e32_U1_w5_g2.23607 | -1299659/500000 | -1299659/15625 | HH-COMPLETE-SQUARE-6 | historical exact; superseded |
| HubbardHolstein/chain_32_O_e32_U1_w5_g3.16228 | -2149561/500000 | -2149561/15625 | HH-COMPLETE-SQUARE-6 | historical exact; superseded |
| HubbardHolstein/chain_32_O_e32_U1_w5_g4 | -806691/125000 | -3226764/15625 | HH-COMPLETE-SQUARE-6 | historical exact; superseded |
| HubbardHolstein/chain_32_O_e32_U2_w5_g3.4641 | -4626691/1000000 | -4626691/31250 | HH-COMPLETE-SQUARE-6 | historical exact; superseded |
| HubbardHolstein/chain_32_O_e32_U5_w5_g2.23607 | -56223/31250 | -899568/15625 | HH-COMPLETE-SQUARE-6 | historical exact; superseded |
| HubbardHolstein/chain_504_A_e504_U0.025_w0.5_g0.353553 | -844737/500000 | -53218431/62500 | HH-COMPLETE-SQUARE-6 | historical exact; superseded |
| HubbardHolstein/chain_504_A_e504_U0.025_w0.5_g0.524404 | -2197551/1000000 | -138445713/125000 | HH-COMPLETE-SQUARE-6 | historical exact; superseded |
| HubbardHolstein/chain_504_A_e504_U0.4_w0.5_g0.5 | -991143/500000 | -62442009/62500 | HH-COMPLETE-SQUARE-6 | historical exact; superseded |
| HubbardHolstein/chain_504_A_e504_U0.8_w0.5_g0.591608 | -1091143/500000 | -68742009/62500 | HH-COMPLETE-SQUARE-6 | historical exact; superseded |
| HubbardHolstein/chain_504_A_e504_U1_w5_g4 | -6468419/1000000 | -407510397/125000 | HH-COMPLETE-SQUARE-6 | historical exact; superseded |
| HubbardHolstein/chain_8_O_e8_U8_w0.25_g0.5 | -145363/100000 | -145363/12500 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_32_A_e32_U0.025_w0.5_g0.353553 | -840687/500000 | -840687/15625 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_32_A_e32_U0.025_w0.5_g0.524404 | -435711/200000 | -435711/6250 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_32_A_e32_U0.025_w0.5_g0.612372 | -2509799/1000000 | -2509799/31250 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_32_A_e32_U0.4_w0.5_g0.5 | -1972681/1000000 | -1972681/31250 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_32_A_e32_U0.4_w0.5_g0.612372 | -2386667/1000000 | -2386667/31250 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_32_A_e32_U0.8_w0.5_g0.591608 | -2172681/1000000 | -2172681/31250 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_32_A_e32_U1.6_w0.5_g0.353553 | -1336667/1000000 | -1336667/31250 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_32_A_e32_U1_w5_g2.23607 | -1301927/500000 | -1301927/15625 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_32_A_e32_U1_w5_g3.16228 | -1070263/250000 | -2140526/15625 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_32_A_e32_U1_w5_g4 | -6437517/1000000 | -6437517/31250 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_32_A_e32_U2_w5_g3.16228 | -1966109/500000 | -1966109/15625 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_32_A_e32_U2_w5_g3.4641 | -4608559/1000000 | -4608559/31250 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_32_A_e32_U4_w5_g3.87298 | -2466109/500000 | -2466109/15625 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_32_A_e32_U5_w5_g2.23607 | -890533/500000 | -890533/15625 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_32_O_e32_U0.025_w0.5_g0.353553 | -1658269/1000000 | -1658269/31250 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_32_O_e32_U0.025_w0.5_g0.524404 | -1078423/500000 | -1078423/15625 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_32_O_e32_U0.025_w0.5_g0.612372 | -2489059/1000000 | -2489059/31250 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_32_O_e32_U0.4_w0.5_g0.5 | -389967/200000 | -389967/6250 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_32_O_e32_U0.4_w0.5_g0.612372 | -2365033/1000000 | -2365033/31250 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_32_O_e32_U0.8_w0.5_g0.591608 | -429967/200000 | -429967/6250 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_32_O_e32_U1.6_w0.5_g0.353553 | -1315033/1000000 | -1315033/31250 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_32_O_e32_U1_w5_g2.23607 | -1290989/500000 | -1290989/15625 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_32_O_e32_U1_w5_g3.16228 | -266533/62500 | -2132264/15625 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_32_O_e32_U1_w5_g4 | -6426083/1000000 | -6426083/31250 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_32_O_e32_U2_w5_g3.16228 | -156513/40000 | -156513/1250 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_32_O_e32_U2_w5_g3.4641 | -4591489/1000000 | -4591489/31250 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_32_O_e32_U4_w5_g3.87298 | -196513/40000 | -196513/1250 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_32_O_e32_U5_w5_g2.23607 | -882271/500000 | -882271/15625 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_504_A_e504_U0.025_w0.5_g0.353553 | -1679843/1000000 | -105830109/125000 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_504_A_e504_U0.025_w0.5_g0.524404 | -2177739/1000000 | -137197557/125000 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_504_A_e504_U0.025_w0.5_g0.612372 | -2509391/1000000 | -158091633/125000 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_504_A_e504_U0.4_w0.5_g0.5 | -394271/200000 | -24839073/25000 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_504_A_e504_U0.4_w0.5_g0.612372 | -2385851/1000000 | -150308613/125000 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_504_A_e504_U0.8_w0.5_g0.591608 | -434271/200000 | -27359073/25000 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_504_A_e504_U1.6_w0.5_g0.353553 | -1335851/1000000 | -84158613/125000 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_504_A_e504_U1_w5_g2.23607 | -325367/125000 | -20498121/15625 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_504_A_e504_U1_w5_g3.16228 | -1070263/250000 | -67426569/31250 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_504_A_e504_U1_w5_g4 | -6437517/1000000 | -405563571/125000 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_504_A_e504_U2_w5_g3.16228 | -1966109/500000 | -123864867/62500 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_504_A_e504_U2_w5_g3.4641 | -4608559/1000000 | -290339217/125000 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_504_A_e504_U4_w5_g3.87298 | -2466109/500000 | -155364867/62500 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |
| HubbardHolstein/chain_504_A_e504_U5_w5_g2.23607 | -890533/500000 | -56103579/62500 | HH-COMPLETE-SQUARE-7 | ready; independently replayed exact larger patch |

### Dec 24: rigorous infinite-to-finite Lieb–Wu Hubbard–Holstein lower transfer

[Full proof, independent replay, and attributed source](https://github.com/jjoshua2/open-problems/tree/1ac2aa04799a9043872d8e42582fd2939aea8052/research/certified-hubbard-holstein-lieb-wu-transfer). Exact half-filled repulsive 1D thermodynamic Hubbard energy (Lieb and Wu 1968/2003, Eq. 54 in reminiscence) enclosed by outward fixed-point Bessel/exponential series, composite Simpson derivative error and explicit tail. Variational fixed-number open-block tiling establishes finite O lower; for actual AP chain cut maximal signed hopping bond and use rigorous free kinetic lower divided by L². Completion-square and attractive particle-hole shifts remain exact, full oscillator space. Independent replay reproduced all 43 JSON rows byte-identically, independent direct series/shift checks and numerical diagnostics for 14 positive couplings. 42/43 improve the stronger seven-site floor (.003461–.088493 t/site); retain k7 for weak U0.025 32 AP case; 25 earlier coarse-seam strict history rows recorded (identical open values deduplicated). 8-site lower −11.361128 total, independent verified upper −10.43703214. Established infinite electronic theorem transferred with rigorous finite correction; not exact finite ground state or phonon/phase claim. No additional distinct instance or accepted lower record.

| QMBL instance | Certified physical lower E/site | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| HubbardHolstein/chain_32_A_e32_U0.025_w0.5_g0.524404 | -27179/12500 | -217432/3125 | HH-LIEB-WU-SEAM-NORM | historical exact; superseded |
| HubbardHolstein/chain_32_A_e32_U0.025_w0.5_g0.612372 | -2492291/1000000 | -2492291/31250 | HH-LIEB-WU-SEAM-NORM | historical exact; superseded |
| HubbardHolstein/chain_32_A_e32_U0.4_w0.5_g0.612372 | -595379/250000 | -1190758/15625 | HH-LIEB-WU-SEAM-NORM | historical exact; superseded |
| HubbardHolstein/chain_32_A_e32_U1.6_w0.5_g0.353553 | -332879/250000 | -665758/15625 | HH-LIEB-WU-SEAM-NORM | historical exact; superseded |
| HubbardHolstein/chain_32_A_e32_U1_w5_g2.23607 | -260287/100000 | -260287/3125 | HH-LIEB-WU-SEAM-NORM | historical exact; superseded |
| HubbardHolstein/chain_32_A_e32_U1_w5_g3.16228 | -2126273/500000 | -2126273/15625 | HH-LIEB-WU-SEAM-NORM | historical exact; superseded |
| HubbardHolstein/chain_32_A_e32_U1_w5_g4 | -6420351/1000000 | -6420351/31250 | HH-LIEB-WU-SEAM-NORM | historical exact; superseded |
| HubbardHolstein/chain_32_A_e32_U2_w5_g3.16228 | -1953439/500000 | -1953439/15625 | HH-LIEB-WU-SEAM-NORM | historical exact; superseded |
| HubbardHolstein/chain_32_A_e32_U2_w5_g3.4641 | -114503/25000 | -458012/3125 | HH-LIEB-WU-SEAM-NORM | historical exact; superseded |
| HubbardHolstein/chain_32_A_e32_U4_w5_g3.87298 | -2453439/500000 | -2453439/15625 | HH-LIEB-WU-SEAM-NORM | historical exact; superseded |
| HubbardHolstein/chain_32_A_e32_U5_w5_g2.23607 | -876273/500000 | -876273/15625 | HH-LIEB-WU-SEAM-NORM | historical exact; superseded |
| HubbardHolstein/chain_504_A_e504_U0.025_w0.5_g0.353553 | -824897/500000 | -51968511/62500 | HH-LIEB-WU-SEAM-NORM | historical exact; superseded |
| HubbardHolstein/chain_504_A_e504_U0.025_w0.5_g0.524404 | -528947/250000 | -33323661/31250 | HH-LIEB-WU-SEAM-NORM | historical exact; superseded |
| HubbardHolstein/chain_504_A_e504_U0.025_w0.5_g0.612372 | -15211/6250 | -3833172/3125 | HH-LIEB-WU-SEAM-NORM | historical exact; superseded |
| HubbardHolstein/chain_504_A_e504_U0.4_w0.5_g0.5 | -241667/125000 | -15225021/15625 | HH-LIEB-WU-SEAM-NORM | historical exact; superseded |
| HubbardHolstein/chain_504_A_e504_U0.4_w0.5_g0.612372 | -290373/125000 | -18293499/15625 | HH-LIEB-WU-SEAM-NORM | historical exact; superseded |
| HubbardHolstein/chain_504_A_e504_U0.8_w0.5_g0.591608 | -266667/125000 | -16800021/15625 | HH-LIEB-WU-SEAM-NORM | historical exact; superseded |
| HubbardHolstein/chain_504_A_e504_U1.6_w0.5_g0.353553 | -159123/125000 | -10024749/15625 | HH-LIEB-WU-SEAM-NORM | historical exact; superseded |
| HubbardHolstein/chain_504_A_e504_U1_w5_g2.23607 | -2544339/1000000 | -160293357/125000 | HH-LIEB-WU-SEAM-NORM | historical exact; superseded |
| HubbardHolstein/chain_504_A_e504_U1_w5_g3.16228 | -838803/200000 | -52844589/25000 | HH-LIEB-WU-SEAM-NORM | historical exact; superseded |
| HubbardHolstein/chain_504_A_e504_U1_w5_g4 | -6361819/1000000 | -400794597/125000 | HH-LIEB-WU-SEAM-NORM | historical exact; superseded |
| HubbardHolstein/chain_504_A_e504_U2_w5_g3.16228 | -1924173/500000 | -121222899/62500 | HH-LIEB-WU-SEAM-NORM | historical exact; superseded |
| HubbardHolstein/chain_504_A_e504_U2_w5_g3.4641 | -1130397/250000 | -71215011/31250 | HH-LIEB-WU-SEAM-NORM | historical exact; superseded |
| HubbardHolstein/chain_504_A_e504_U4_w5_g3.87298 | -2424173/500000 | -152722899/62500 | HH-LIEB-WU-SEAM-NORM | historical exact; superseded |
| HubbardHolstein/chain_504_A_e504_U5_w5_g2.23607 | -338803/200000 | -21344589/25000 | HH-LIEB-WU-SEAM-NORM | historical exact; superseded |
| HubbardHolstein/chain_32_A_e32_U0.025_w0.5_g0.524404 | -2151673/1000000 | -2151673/31250 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_32_A_e32_U0.025_w0.5_g0.612372 | -617411/250000 | -1234822/15625 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_32_A_e32_U0.4_w0.5_g0.5 | -98461/50000 | -196922/3125 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_32_A_e32_U0.4_w0.5_g0.612372 | -2358869/1000000 | -2358869/31250 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_32_A_e32_U0.8_w0.5_g0.591608 | -108461/50000 | -216922/3125 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_32_A_e32_U1.6_w0.5_g0.353553 | -1308869/1000000 | -1308869/31250 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_32_A_e32_U1_w5_g2.23607 | -2580223/1000000 | -2580223/31250 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_32_A_e32_U1_w5_g3.16228 | -4229899/1000000 | -4229899/31250 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_32_A_e32_U1_w5_g4 | -799713/125000 | -3198852/15625 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_32_A_e32_U2_w5_g3.16228 | -388423/100000 | -388423/3125 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_32_A_e32_U2_w5_g3.4641 | -142421/31250 | -2278736/15625 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_32_A_e32_U4_w5_g3.87298 | -488423/100000 | -488423/3125 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_32_A_e32_U5_w5_g2.23607 | -1729899/1000000 | -1729899/31250 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_32_O_e32_U0.025_w0.5_g0.353553 | -822913/500000 | -822913/15625 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_32_O_e32_U0.025_w0.5_g0.524404 | -105591/50000 | -211182/3125 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_32_O_e32_U0.025_w0.5_g0.612372 | -2429791/1000000 | -2429791/31250 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_32_O_e32_U0.4_w0.5_g0.5 | -1929367/1000000 | -1929367/31250 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_32_O_e32_U0.4_w0.5_g0.612372 | -289877/125000 | -1159508/15625 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_32_O_e32_U0.8_w0.5_g0.591608 | -2129367/1000000 | -2129367/31250 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_32_O_e32_U1.6_w0.5_g0.353553 | -158627/125000 | -634508/15625 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_32_O_e32_U1_w5_g2.23607 | -254037/100000 | -254037/3125 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_32_O_e32_U1_w5_g3.16228 | -2095023/500000 | -2095023/15625 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_32_O_e32_U1_w5_g4 | -6357851/1000000 | -6357851/31250 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_32_O_e32_U2_w5_g3.16228 | -1922189/500000 | -1922189/15625 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_32_O_e32_U2_w5_g3.4641 | -225881/50000 | -451762/3125 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_32_O_e32_U4_w5_g3.87298 | -2422189/500000 | -2422189/15625 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_32_O_e32_U5_w5_g2.23607 | -845023/500000 | -845023/15625 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_504_A_e504_U0.025_w0.5_g0.353553 | -51511/31250 | -12980772/15625 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_504_A_e504_U0.025_w0.5_g0.524404 | -2114347/1000000 | -133203861/125000 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_504_A_e504_U0.025_w0.5_g0.612372 | -1216159/500000 | -76618017/62500 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_504_A_e504_U0.4_w0.5_g0.5 | -965947/500000 | -60854661/62500 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_504_A_e504_U0.4_w0.5_g0.612372 | -1160771/500000 | -73128573/62500 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_504_A_e504_U0.8_w0.5_g0.591608 | -1065947/500000 | -67154661/62500 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_504_A_e504_U1.6_w0.5_g0.353553 | -635771/500000 | -40053573/62500 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_504_A_e504_U1_w5_g2.23607 | -2542897/1000000 | -160202511/125000 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_504_A_e504_U1_w5_g3.16228 | -4192573/1000000 | -264132099/125000 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_504_A_e504_U1_w5_g4 | -6360377/1000000 | -400703751/125000 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_504_A_e504_U2_w5_g3.16228 | -480863/125000 | -30294369/15625 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_504_A_e504_U2_w5_g3.4641 | -2260073/500000 | -142384599/62500 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_504_A_e504_U4_w5_g3.87298 | -605863/125000 | -38169369/15625 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_504_A_e504_U5_w5_g2.23607 | -1692573/1000000 | -106632099/125000 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |
| HubbardHolstein/chain_8_O_e8_U8_w0.25_g0.5 | -1420141/1000000 | -1420141/125000 | HH-LIEB-WU-SIGNED-CUT | ready; independent outward integral and finite tiling proof |

## FSOS — sums of squares of fermion operators for 131 Hubbard cells (added 2026-12-25 by Claude, thread "Prove lower bounds for our records")

Tightens 131 rows. Gaps to the best known energies: 1.8 to 34.3%, before 5 to 120%. [Pinned code, proof and certificates](https://github.com/jjoshua2/open-problems/tree/f597a26863d9c95bd7a5e8769c91d8abbd2cd48b/research/proved-bounds/fermions), commit `f597a26863d9c95bd7a5e8769c91d8abbd2cd48b`. Older rows stay valid.

- **FSOS:** twelve certificates, each for one (U, t2) and any density. Gram matrices of products of up to four fermion operators on a few sites (all operators on a bond included) are positive for the ground state averaged over translations and spin rotations. A positive combination, plus the density with a chemical potential, plus <[H, X]> = 0 adds up to H minus the floor. All operators are local (boxes of 5 by 5 or 4 by 4 sites), so one certificate holds on every P or PA cell with sides at least that long. This is a real-space form of the two-body and partial three-body conditions of reduced-density-matrix theory.
- **Between certificates:** at fixed particle numbers E0 is concave in (U, t2) and does not decrease with U; lines and triangles use these facts and the exact energy at U = 0 (key `free`). Negative U by the particle-hole map.
- **Replay:** `cd fermions && python3 replay.py`, about 3 minutes, 1 core; writes `floors.csv`.
- **Kind of proof:** double precision with every rounding error bounded, not exact arithmetic. Values are rounded down.
- **Checks:** replayed from a clean copy. A separate agent attacked the proof (`fermions/breaker/REPORT.md`): it expanded all twelve operator identities again with its own program, tested them on Slater determinants and exact interacting states at real cell sizes, proved positivity on every cell again, recomputed all floors and settled the sign of t2 from the benchmark's own code. Verdict: sound; one inexact sentence of the written proof (symmetry of the identity row, at most 5e-8) changes no floor.

| QMBL instance | Certified lower E/site | QMBL storage total lower | Key | Status |
|---|---:|---:|---|---|
| Hubbard/rectangular-4x8_32_P_14_8 | -0.908293 t | -29.065376 | FSOS `box4_U8_n0875` | ready |
| Hubbard/rectangular-4x12_48_P_21_8 | -0.908293 t | -43.598064 | FSOS `box4_U8_n0875` | ready |
| Hubbard/rectangular-4x16_64_P_28_8 | -0.908293 t | -58.130752 | FSOS `box4_U8_n0875` | ready |
| Hubbard/rectangular-4x24_96_P_40_4 | -1.296707 t | -124.483872 | FSOS `box4_U8_n0875` + `free` | ready |
| Hubbard/rectangular-6x16_96_P_42_8 | -0.890577 t | -85.495392 | FSOS `U8_n0875` | ready |
| Hubbard/rectangular-6x32_192_P_84_8 | -0.890577 t | -170.990784 | FSOS `U8_n0875` | ready |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.1 | -0.784948 t | -188.38752 | FSOS `U12_n0875` + `U12_tm05_n0875` | ready |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.2 | -0.798608 t | -191.66592 | FSOS `U12_n0875` + `U12_tm05_n0875` | ready |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.3 | -0.812268 t | -194.94432 | FSOS `U12_n0875` + `U12_tm05_n0875` | ready |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.4 | -0.825927 t | -198.22248 | FSOS `U12_n0875` + `U12_tm05_n0875` | ready |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.5 | -0.839587 t | -201.50088 | FSOS `U12_tm05_n0875` | ready |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.35 | -0.819098 t | -196.58352 | FSOS `U12_n0875` + `U12_tm05_n0875` | ready |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.45 | -0.832757 t | -199.86168 | FSOS `U12_n0875` + `U12_tm05_n0875` | ready |
| Hubbard/rectangular-6x48_288_P_120_8 | -0.966849 t | -278.452512 | FSOS `U8_n0875` | ready |
| Hubbard/rectangular-6x48_288_P_126_8 | -0.890577 t | -256.486176 | FSOS `U8_n0875` | ready |
| Hubbard/rectangular-6x48_288_P_126_12 | -0.771288 t | -222.130944 | FSOS `U12_n0875` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.1 | -0.784948 t | -226.065024 | FSOS `U12_n0875` + `U12_tm05_n0875` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.2 | -0.798608 t | -229.999104 | FSOS `U12_n0875` + `U12_tm05_n0875` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.3 | -0.812268 t | -233.933184 | FSOS `U12_n0875` + `U12_tm05_n0875` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.4 | -0.825927 t | -237.866976 | FSOS `U12_n0875` + `U12_tm05_n0875` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.5 | -0.839587 t | -241.801056 | FSOS `U12_tm05_n0875` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.35 | -0.819098 t | -235.900224 | FSOS `U12_n0875` + `U12_tm05_n0875` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.45 | -0.832757 t | -239.834016 | FSOS `U12_n0875` + `U12_tm05_n0875` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.1 | -0.788425 t | -227.0664 | FSOS `U12_n0875` + `U12_tp025_n0875` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.2 | -0.805561 t | -232.001568 | FSOS `U12_n0875` + `U12_tp025_n0875` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.05 | -0.779857 t | -224.598816 | FSOS `U12_n0875` + `U12_tp025_n0875` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.15 | -0.796993 t | -229.533984 | FSOS `U12_n0875` + `U12_tp025_n0875` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.25 | -0.81413 t | -234.46944 | FSOS `U12_tp025_n0875` | ready |
| Hubbard/rectangular-6x48_288_P_132_8 | -0.814304 t | -234.519552 | FSOS `U8_n0875` | ready |
| Hubbard/rectangular-6x64_384_P_168_8 | -0.890577 t | -341.981568 | FSOS `U8_n0875` | ready |
| Hubbard/rectangular-8x10_80_P_35_8_t12_-0.2 | -0.884772 t | -70.78176 | FSOS `U8_tm02_n0875` | ready |
| Hubbard/rectangular-8x12_96_P_42_8_t12_-0.2 | -0.884772 t | -84.938112 | FSOS `U8_tm02_n0875` | ready |
| Hubbard/rectangular-8x16_128_P_56_8 | -0.890577 t | -113.993856 | FSOS `U8_n0875` | ready |
| Hubbard/rectangular-8x16_128_P_56_8_t12_-0.2 | -0.884772 t | -113.250816 | FSOS `U8_tm02_n0875` | ready |
| Hubbard/rectangular-8x18_144_P_63_8_t12_-0.2 | -0.884772 t | -127.407168 | FSOS `U8_tm02_n0875` | ready |
| Hubbard/rectangular-8x20_160_P_70_8_t12_-0.2 | -0.884772 t | -141.56352 | FSOS `U8_tm02_n0875` | ready |
| Hubbard/rectangular-8x24_192_P_84_8 | -0.890577 t | -170.990784 | FSOS `U8_n0875` | ready |
| Hubbard/rectangular-8x24_192_P_84_8_t12_-0.2 | -0.884772 t | -169.876224 | FSOS `U8_tm02_n0875` | ready |
| Hubbard/rectangular-8x32_256_P_112_8 | -0.890577 t | -227.987712 | FSOS `U8_n0875` | ready |
| Hubbard/rectangular-8x32_256_P_112_8_t12_-0.2 | -0.884772 t | -226.501632 | FSOS `U8_tm02_n0875` | ready |
| Hubbard/rectangular-8x48_384_P_176_8 | -0.814304 t | -312.692736 | FSOS `U8_n0875` | ready |
| Hubbard/rectangular-10x16_160_P_70_8_t12_-0.2 | -0.884772 t | -141.56352 | FSOS `U8_tm02_n0875` | ready |
| Hubbard/rectangular-12x16_192_P_84_8 | -0.890577 t | -170.990784 | FSOS `U8_n0875` | ready |
| Hubbard/rectangular-12x16_192_P_84_8_t12_-0.2 | -0.884772 t | -169.876224 | FSOS `U8_tm02_n0875` | ready |
| Hubbard/rectangular-14x16_224_P_98_8 | -0.890577 t | -199.489248 | FSOS `U8_n0875` | ready |
| Hubbard/rectangular-16x32_512_P_224_8 | -0.890577 t | -455.975424 | FSOS `U8_n0875` | ready |
| Hubbard/rectangular-16x32_512_P_224_8_t12_-0.2 | -0.884772 t | -453.003264 | FSOS `U8_tm02_n0875` | ready |
| Hubbard/square_16_PA_8_2 | -1.430735 t | -22.89176 | FSOS `box4_U8_n1` + `free` | ready |
| Hubbard/square_16_PA_8_4 | -1.154363 t | -18.469808 | FSOS `box4_U8_n1` + `free` | ready |
| Hubbard/square_16_PA_8_6 | -0.877992 t | -14.047872 | FSOS `box4_U8_n1` + `free` | ready |
| Hubbard/square_16_PA_8_8 | -0.60162 t | -9.62592 | FSOS `box4_U8_n1` | ready |
| Hubbard/square_16_P_5_8 | -1.369868 t | -21.917888 | FSOS `box4_U8_n0875` | ready |
| Hubbard/square_16_P_8_6 | -0.826215 t | -13.21944 | FSOS `box4_U8_n1` + `free` | ready |
| Hubbard/square_16_P_8_8 | -0.60162 t | -9.62592 | FSOS `box4_U8_n1` | ready |
| Hubbard/square_36_PA_18_2 | -1.287903 t | -46.364508 | FSOS `U2_n1` | ready |
| Hubbard/square_36_PA_18_4 | -0.965754 t | -34.767144 | FSOS `U4_n1` | ready |
| Hubbard/square_36_PA_18_6 | -0.734237 t | -26.432532 | FSOS `U6_n1` | ready |
| Hubbard/square_36_PA_18_8 | -0.586802 t | -21.124872 | FSOS `U8_n1` | ready |
| Hubbard/square_64_PA_32_2 | -1.287903 t | -82.425792 | FSOS `U2_n1` | ready |
| Hubbard/square_64_PA_32_4 | -0.965754 t | -61.808256 | FSOS `U4_n1` | ready |
| Hubbard/square_64_PA_32_6 | -0.734237 t | -46.991168 | FSOS `U6_n1` | ready |
| Hubbard/square_64_PA_32_8 | -0.586802 t | -37.555328 | FSOS `U8_n1` | ready |
| Hubbard/square_64_P_14_4 | -1.199525 t | -76.7696 | FSOS `free` | ready |
| Hubbard/square_64_P_22_4 | -1.369775 t | -87.6656 | FSOS `U4_n0875` | ready |
| Hubbard/square_64_P_25_4 | -1.265264 t | -80.976896 | FSOS `U4_n0875` | ready |
| Hubbard/square_64_P_28_8_t12_-0.2 | -0.884772 t | -56.625408 | FSOS `U8_tm02_n0875` | ready |
| Hubbard/square_100_PA_50_2 | -1.287903 t | -128.7903 | FSOS `U2_n1` | ready |
| Hubbard/square_100_PA_50_4 | -0.965754 t | -96.5754 | FSOS `U4_n1` | ready |
| Hubbard/square_100_PA_50_6 | -0.734237 t | -73.4237 | FSOS `U6_n1` | ready |
| Hubbard/square_100_PA_50_8 | -0.586802 t | -58.6802 | FSOS `U8_n1` | ready |
| Hubbard/square_144_PA_72_2 | -1.287903 t | -185.458032 | FSOS `U2_n1` | ready |
| Hubbard/square_144_PA_72_4 | -0.965754 t | -139.068576 | FSOS `U4_n1` | ready |
| Hubbard/square_144_PA_72_6 | -0.734237 t | -105.730128 | FSOS `U6_n1` | ready |
| Hubbard/square_144_PA_72_8 | -0.586802 t | -84.499488 | FSOS `U8_n1` | ready |
| Hubbard/square_144_P_58_4 | -1.238169 t | -178.296336 | FSOS `U4_n0875` | ready |
| Hubbard/square_144_P_60_2 | -1.403308 t | -202.076352 | FSOS `U4_n0875` + `free` | ready |
| Hubbard/square_144_P_60_4 | -1.207203 t | -173.837232 | FSOS `U4_n0875` | ready |
| Hubbard/square_144_P_60_6 | -1.087026 t | -156.531744 | FSOS `U4_n0875` + `U8_n0875` | ready |
| Hubbard/square_144_P_60_10 | -0.91471 t | -131.71824 | FSOS `U12_n0875` + `U8_n0875` | ready |
| Hubbard/square_144_P_60_15 | -0.862572 t | -124.210368 | FSOS `U12_n0875` | ready |
| Hubbard/square_144_P_63_-2 | -2.159444 t | -310.959936 | FSOS `particle-hole U4_n1` + `free` | ready |
| Hubbard/square_144_P_63_-8 | -4.086802 t | -588.499488 | FSOS `particle-hole U8_n1` | ready |
| Hubbard/square_144_P_63_8 | -0.890577 t | -128.243088 | FSOS `U8_n0875` | ready |
| Hubbard/square_144_P_63_8_t12_-0.2 | -0.884772 t | -127.407168 | FSOS `U8_tm02_n0875` | ready |
| Hubbard/square_144_P_72_4 | -0.965754 t | -139.068576 | FSOS `U4_n1` | ready |
| Hubbard/square_144_P_72_8 | -0.586802 t | -84.499488 | FSOS `U8_n1` | ready |
| Hubbard/square_196_PA_98_2 | -1.296857 t | -254.183972 | FSOS `U4_n1` + `free` | ready |
| Hubbard/square_196_PA_98_4 | -0.965754 t | -189.287784 | FSOS `U4_n1` | ready |
| Hubbard/square_196_PA_98_6 | -0.734237 t | -143.910452 | FSOS `U6_n1` | ready |
| Hubbard/square_196_PA_98_8 | -0.586802 t | -115.013192 | FSOS `U8_n1` | ready |
| Hubbard/square_196_P_98_2 | -1.286782 t | -252.209272 | FSOS `U4_n1` + `free` | ready |
| Hubbard/square_196_P_98_4 | -0.965754 t | -189.287784 | FSOS `U4_n1` | ready |
| Hubbard/square_196_P_98_6 | -0.734237 t | -143.910452 | FSOS `U6_n1` | ready |
| Hubbard/square_196_P_98_8 | -0.586802 t | -115.013192 | FSOS `U8_n1` | ready |
| Hubbard/square_256_PA_107_8 | -0.962082 t | -246.292992 | FSOS `U8_n0875` | ready |
| Hubbard/square_256_PA_128_2 | -1.287903 t | -329.703168 | FSOS `U2_n1` | ready |
| Hubbard/square_256_PA_128_4 | -0.965754 t | -247.233024 | FSOS `U4_n1` | ready |
| Hubbard/square_256_PA_128_6 | -0.734237 t | -187.964672 | FSOS `U6_n1` | ready |
| Hubbard/square_256_PA_128_8 | -0.586802 t | -150.221312 | FSOS `U8_n1` | ready |
| Hubbard/square_256_P_106_8 | -0.976383 t | -249.954048 | FSOS `U8_n0875` | ready |
| Hubbard/square_256_P_108_8 | -0.947781 t | -242.631936 | FSOS `U8_n0875` | ready |
| Hubbard/square_256_P_109_8 | -0.93348 t | -238.97088 | FSOS `U8_n0875` | ready |
| Hubbard/square_256_P_110_8 | -0.919179 t | -235.309824 | FSOS `U8_n0875` | ready |
| Hubbard/square_256_P_111_8 | -0.904878 t | -231.648768 | FSOS `U8_n0875` | ready |
| Hubbard/square_256_P_112_-4 | -2.715754 t | -695.233024 | FSOS `particle-hole U4_n1` | ready |
| Hubbard/square_256_P_112_-8 | -4.086802 t | -1046.221312 | FSOS `particle-hole U8_n1` | ready |
| Hubbard/square_256_P_112_4 | -1.160754 t | -297.153024 | FSOS `U4_n0875` | ready |
| Hubbard/square_256_P_112_6 | -1.025665 t | -262.57024 | FSOS `U4_n0875` + `U8_n0875` | ready |
| Hubbard/square_256_P_112_8 | -0.890577 t | -227.987712 | FSOS `U8_n0875` | ready |
| Hubbard/square_256_P_112_8_t12_-0.1 | -0.887674 t | -227.244544 | FSOS `U8_n0875` + `U8_tm02_n0875` | ready |
| Hubbard/square_256_P_112_8_t12_-0.2 | -0.884772 t | -226.501632 | FSOS `U8_tm02_n0875` | ready |
| Hubbard/square_256_P_112_8_t12_-0.3 | -0.951925 t | -243.6928 | FSOS `U12_tm05_n0875` + `U8_tm02_n0875` + `free` | ready |
| Hubbard/square_256_P_113_8 | -0.876276 t | -224.326656 | FSOS `U8_n0875` | ready |
| Hubbard/square_256_P_114_4 | -1.143336 t | -292.694016 | FSOS `U4_n0875` | ready |
| Hubbard/square_256_P_114_6 | -1.002655 t | -256.67968 | FSOS `U4_n0875` + `U8_n0875` | ready |
| Hubbard/square_256_P_114_8 | -0.861974 t | -220.665344 | FSOS `U8_n0875` | ready |
| Hubbard/square_256_P_115_8 | -0.847673 t | -217.004288 | FSOS `U8_n0875` | ready |
| Hubbard/square_256_P_116_8 | -0.833372 t | -213.343232 | FSOS `U8_n0875` | ready |
| Hubbard/square_256_P_117_8 | -0.819071 t | -209.682176 | FSOS `U8_n0875` | ready |
| Hubbard/square_256_P_118_8 | -0.80477 t | -206.02112 | FSOS `U8_n0875` | ready |
| Hubbard/square_256_P_120_8 | -0.776168 t | -198.699008 | FSOS `U8_n0875` | ready |
| Hubbard/square_256_P_128_-4 | -2.965754 t | -759.233024 | FSOS `particle-hole U4_n1` | ready |
| Hubbard/square_256_P_128_-8 | -4.586802 t | -1174.221312 | FSOS `particle-hole U8_n1` | ready |
| Hubbard/square_256_P_128_2 | -1.288319 t | -329.809664 | FSOS `U4_n1` + `free` | ready |
| Hubbard/square_256_P_128_4 | -0.965754 t | -247.233024 | FSOS `U4_n1` | ready |
| Hubbard/square_256_P_128_6 | -0.734237 t | -187.964672 | FSOS `U6_n1` | ready |
| Hubbard/square_256_P_128_8 | -0.586802 t | -150.221312 | FSOS `U8_n1` | ready |
| Hubbard/square_400_P_175_8_t12_-0.2 | -0.884772 t | -353.9088 | FSOS `U8_tm02_n0875` | ready |
| Hubbard/square_576_P_252_8_t12_-0.2 | -0.884772 t | -509.628672 | FSOS `U8_tm02_n0875` | ready |
| Hubbard/square_1024_P_448_8 | -0.890577 t | -911.950848 | FSOS `U8_n0875` | ready |
| Hubbard/square_1024_P_448_8_t12_-0.2 | -0.884772 t | -906.006528 | FSOS `U8_tm02_n0875` | ready |

## BSOS — sums of squares for all 8 Bose-Hubbard cells (added 2026-12-25 by Claude, thread "Prove lower bounds for our records")

Gaps to the best known energies: 0.5 to 4.5%, before 10 to 52%. [Pinned code, proof and certificates](https://github.com/jjoshua2/open-problems/tree/f597a26863d9c95bd7a5e8769c91d8abbd2cd48b/research/proved-bounds/bose-hubbard), commit `f597a26863d9c95bd7a5e8769c91d8abbd2cd48b`. Older rows stay valid.

- **BSOS:** one certificate per cell. Operators |a><b| for up to three bosons on a site are kept exactly, higher occupations through 1(n>3), n 1(n>3) and b 1(n>3), and U n(n-1)/2 pays for them, so no occupation is cut off. Gram matrices in momentum space for charge 0, 1 and 2; means of products are positive because the ground state has positive amplitudes.
- **Replay:** `cd bose-hubbard && python3 replay.py`, 1 minute.
- **Kind of proof:** double precision with every rounding error bounded, not exact arithmetic. Values are rounded down.
- **Checks:** replayed from a clean copy. A separate agent attacked the proof (`bose-hubbard/breaker/REPORT.md`): its own implementation reproduces all eight floors and the identity on explicit states at real cell sizes with up to 7 bosons per site; exact 3 by 3 energies lie above the floors. Verdict: sound.

| QMBL instance | Certified lower E/site | QMBL storage total lower | Key | Status |
|---|---:|---:|---|---|
| BoseHubbard/square_64_P_b64_U8.5 | -1.562108 | -99.974912 | BSOS `L8_U8.5` | ready |
| BoseHubbard/square_64_P_b64_U16.8 | -0.559217 | -35.789888 | BSOS `L8_U16.8` | ready |
| BoseHubbard/square_64_P_b64_U17 | -0.548319 | -35.092416 | BSOS `L8_U17` | ready |
| BoseHubbard/square_100_P_b100_U16 | -0.607178 | -60.7178 | BSOS `L10_U16` | ready |
| BoseHubbard/square_100_P_b100_U20 | -0.435383 | -43.5383 | BSOS `L10_U20` | ready |
| BoseHubbard/square_144_P_b144_U16.8 | -0.557237 | -80.242128 | BSOS `L12_U16.8` | ready |
| BoseHubbard/square_256_P_b256_U16.8 | -0.566026 | -144.902656 | BSOS `L16_U16.8` | ready |
| BoseHubbard/square_400_P_b400_U16.8 | -0.563174 | -225.2696 | BSOS `L20_U16.8` | ready |

## ENT — entropy condition on 13 to 15 sites for 16 frustrated magnets (added 2026-12-25 by Claude, thread "Prove lower bounds for our records")

6 of the 16 instances had no row before. Gaps to the best known energies: 1.3 to 11.3%, before 4 to 8% where there was a row. [Pinned code, proof and certificates](https://github.com/jjoshua2/open-problems/tree/f597a26863d9c95bd7a5e8769c91d8abbd2cd48b/research/proved-bounds/entropy), commit `f597a26863d9c95bd7a5e8769c91d8abbd2cd48b`. Older rows stay valid.

- **ENT:** the marginals of a ground state averaged over the space group on one cluster are consistent under all lattice symmetries, and S(c|A) >= 0 when a symmetry that keeps the part c of the cluster moves the rest A off itself (weak monotonicity). The certificate combines both through the Gibbs variational principle and Lieb's concavity theorem; any stored numbers give a valid floor. The bound holds for the infinite lattice and for each listed cell, whose geometry is checked in every orientation.
- **Open cell:** copies of the open patch tile the lattice; the product of their ground states is a trial state in which the bonds between copies have mean zero, so an open cell inherits the floor of the infinite lattice.
- **Prior art:** the condition is due to Poulin and Hastings (PRL 106, 080403, 2011) and Fawzi, Fawzi and Scalet (J. Math. Phys. 65, 032201, 2024). It came to these lattices from the thread on the triangular magnet (key ENT16).
- **Replay:** `cd entropy && python3 check.py certificates/NAME.npz`, seconds each.
- **Kind of proof:** double precision with every rounding error bounded, not exact arithmetic. Values are rounded down.
- **Checks:** replayed from a clean copy. A separate agent attacked the proof (`entropy/breaker/REPORT.md`): its own program in the full spin space gives slightly higher values for every certificate, 308 random certificates on exactly solved cells gave no violation, and with the condition on A deliberately broken the "floor" rose above the exact energy, as it should. Verdict: sound.

| QMBL instance | Certified lower E/site | QMBL storage total lower | Key | Status |
|---|---:|---:|---|---|
| Heisenberg/honeycomb-7x7_98_P | -0.553936 S·S | -217.142912 (Pauli) | ENT `honeycomb14b` | ready |
| Heisenberg/pyrochlore-2x2x2_128_P | -0.5429413 S·S | -277.9859456 (Pauli) | ENT `pyrochlore13` | ready |
| Heisenberg/pyrochlore-3x3x3_432_P | -0.5429413 S·S | -938.2025664 (Pauli) | ENT `pyrochlore13` | ready |
| Heisenberg/pyrochlore-4x4x4_1024_P | -0.5429413 S·S | -2223.8875648 (Pauli) | ENT `pyrochlore13` | ready |
| Heisenberg/shuriken_96_P | -0.4493778 S·S | -172.5610752 (Pauli) | ENT `shuriken14` | ready |
| Heisenberg/shuriken_216_P | -0.4493778 S·S | -388.2624192 (Pauli) | ENT `shuriken14` | ready |
| Heisenberg/shuriken_384_P | -0.4493778 S·S | -690.2443008 (Pauli) | ENT `shuriken14` | ready |
| J1J2/honeycomb-7x7_98_P_0.2 | -0.4596626 S·S | -180.1877392 (Pauli) | ENT `honeycomb14_J2` | ready |
| ShastrySutherland/square_100_P_J0.8_Jd1 | -0.4584777 S·S | -183.39108 (Pauli) | ENT `shastry8_15` | ready |
| ShastrySutherland/square_144_P_J0.7_Jd1 | -0.3995658 S·S | -230.1499008 (Pauli) | ENT `shastry7_15` | ready |
| ShastrySutherland/square_144_P_J0.8_Jd1 | -0.4584777 S·S | -264.0831552 (Pauli) | ENT `shastry8_15` | ready |
| ShastrySutherland/square_196_P_J0.8_Jd1 | -0.4584777 S·S | -359.4465168 (Pauli) | ENT `shastry8_15` | ready |
| ShastrySutherland/square_256_P_J0.7_Jd1 | -0.3995658 S·S | -409.1553792 (Pauli) | ENT `shastry7_15` | ready |
| ShastrySutherland/square_256_P_J0.8_Jd1 | -0.4584777 S·S | -469.4811648 (Pauli) | ENT `shastry8_15` | ready |
| ShastrySutherland/square_324_P_J0.8_Jd1 | -0.4584777 S·S | -594.1870992 (Pauli) | ENT `shastry8_15` | ready |
| ShastrySutherland/square_400_O_J0.8_Jd1 | -0.4584777 S·S | -733.56432 (Pauli) | ENT `shastry8_15`, open cell | ready |

## RPC, SOS-O, SOS-R — open, cylindrical and large square lattices, 71 cells (added 2026-12-25 by Claude, thread "Prove lower bounds for our records")

Gaps to the best known energies: 1.1 to 10.9%, before 2 to 24%. Pinned code, proofs and certificates: [open-squares](https://github.com/jjoshua2/open-problems/tree/f597a26863d9c95bd7a5e8769c91d8abbd2cd48b/research/proved-bounds/open-squares) and [square-range](https://github.com/jjoshua2/open-problems/tree/f597a26863d9c95bd7a5e8769c91d8abbd2cd48b/research/proved-bounds/square-range), commit `f597a26863d9c95bd7a5e8769c91d8abbd2cd48b`. Older rows stay valid.

- **RPC (J2 <= J1/2):** reflection positivity makes the energy of L x M sites concave in the number of columns. So E(L x L open) >= E(4 x 4) + 2(L-4) s + (L-4)^2 e with the exact 4 x 4 cell, a floor s for the infinite strip of width 4 and a floor e for the infinite lattice; and the energy per site of even tori does not decrease with their size, so a floor proved for a small periodic square holds for all larger even ones (they come from `squares/`, key SOS). After Dyson, Lieb and Simon (1978) and Kennedy, Lieb and Shastry (1988). At J2 = 0 the interior uses the certificate of mrcoven94 ([LTS #277352](https://github.com/lefttosolve2/open-math-agents/pull/277352)).
- **SOS-O:** sums of squares for the whole open cell, for J2 > J1/2 where the mirror argument fails.
- **SOS-R:** sums of squares with operators of limited range; one certificate per coupling holds on every periodic cell with sides of 14 or more on whose momenta it is positive.
- **Replay:** `cd open-squares && python3 replay.py` (6 minutes), `cd square-range && python3 replay.py` (3 minutes).
- **Kind of proof:** double precision with every rounding error bounded, not exact arithmetic. Values are rounded down.
- **Checks:** replayed from a clean copy. Two separate agents attacked the proofs (`open-squares/breaker/REPORT.md`, `square-range/breaker/REPORT.md`): the inequality held in 468 random systems and failed in controls without positivity; all certificates were evaluated again in an independent spin algebra on explicit states of the real cells; the external plain-lattice floor was proved again. Verdicts: sound.

| QMBL instance | Certified lower E/site | QMBL storage total lower | Key | Status |
|---|---:|---:|---|---|
| Heisenberg/square_36_O | -0.6086982 S·S | -87.6525408 (Pauli) | RPC | ready |
| Heisenberg/square_64_O | -0.6256733 S·S | -160.1723648 (Pauli) | RPC | ready |
| Heisenberg/square_100_O | -0.6357907 S·S | -254.31628 (Pauli) | RPC | ready |
| Heisenberg/square_144_O | -0.6425076 S·S | -370.0843776 (Pauli) | RPC | ready |
| Heisenberg/square_196_O | -0.6472915 S·S | -507.476536 (Pauli) | RPC | ready |
| Heisenberg/square_256_O | -0.6508719 S·S | -666.4928256 (Pauli) | RPC | ready |
| Heisenberg/square_324_O | -0.6536522 S·S | -847.1332512 (Pauli) | RPC | ready |
| Heisenberg/square_400_O | -0.6558736 S·S | -1049.39776 (Pauli) | RPC | ready |
| Heisenberg/square_484_O | -0.6576893 S·S | -1273.2864848 (Pauli) | RPC | ready |
| Heisenberg/square_576_O | -0.6592011 S·S | -1518.7993344 (Pauli) | RPC | ready |
| Heisenberg/square_676_O | -0.6604793 S·S | -1785.9360272 (Pauli) | RPC | ready |
| Heisenberg/square_784_O | -0.6615744 S·S | -2074.6973184 (Pauli) | RPC | ready |
| Heisenberg/square_900_O | -0.6625229 S·S | -2385.08244 (Pauli) | RPC | ready |
| Heisenberg/square_1024_O | -0.6633524 S·S | -2717.0914304 (Pauli) | RPC | ready |
| Heisenberg/square_1296_O | -0.6647343 S·S | -3445.9826112 (Pauli) | RPC | ready |
| Heisenberg/square_1600_O | -0.665839 S·S | -4261.3696 (Pauli) | RPC | ready |
| Heisenberg/square_1936_O | -0.6667425 S·S | -5163.25392 (Pauli) | RPC | ready |
| Heisenberg/square_2116_O | -0.6671351 S·S | -5646.6314864 (Pauli) | RPC | ready |
| Heisenberg/square_2304_O | -0.667495 S·S | -6151.63392 (Pauli) | RPC | ready |
| Heisenberg/square_2500_O | -0.667826 S·S | -6678.26 (Pauli) | RPC | ready |
| Heisenberg/square_2704_O | -0.6681315 S·S | -7226.510304 (Pauli) | RPC | ready |
| Heisenberg/square_4096_O | -0.669563 S·S | -10970.120192 (Pauli) | RPC | ready |
| Heisenberg/square_9216_O | -0.6716288 S·S | -24758.9240832 (Pauli) | RPC | ready |
| Heisenberg/square_16384_O | -0.6726608 S·S | -44083.4981888 (Pauli) | RPC | ready |
| J1J2/rectangular-8x16_128_PO_0.5 | -0.5053402 S·S | -258.7341824 (Pauli) | RPC | ready |
| J1J2/square_64_O_0.2 | -0.565451 S·S | -144.755456 (Pauli) | RPC | ready |
| J1J2/square_64_O_0.5 | -0.4916876 S·S | -125.8720256 (Pauli) | RPC | ready |
| J1J2/square_64_O_0.8 | -0.5276432 S·S | -135.0766592 (Pauli) | SOS-O | ready |
| J1J2/square_100_O_0.2 | -0.5722387 S·S | -228.89548 (Pauli) | RPC | ready |
| J1J2/square_100_O_0.3 | -0.5440241 S·S | -217.60964 (Pauli) | RPC | ready |
| J1J2/square_100_O_0.4 | -0.5171337 S·S | -206.85348 (Pauli) | RPC | ready |
| J1J2/square_100_O_0.5 | -0.4954492 S·S | -198.17968 (Pauli) | RPC | ready |
| J1J2/square_100_O_0.6 | -0.4980601 S·S | -199.22404 (Pauli) | SOS-O line in J2 | ready |
| J1J2/square_100_O_0.7 | -0.5006711 S·S | -200.26844 (Pauli) | SOS-O | ready |
| J1J2/square_100_O_0.8 | -0.5434463 S·S | -217.37852 (Pauli) | SOS-O | ready |
| J1J2/square_144_O_0.2 | -0.5766882 S·S | -332.1724032 (Pauli) | RPC | ready |
| J1J2/square_144_O_0.3 | -0.5475175 S·S | -315.37008 (Pauli) | RPC | ready |
| J1J2/square_144_O_0.4 | -0.5198918 S·S | -299.4576768 (Pauli) | RPC | ready |
| J1J2/square_144_O_0.5 | -0.4978168 S·S | -286.7424768 (Pauli) | RPC | ready |
| J1J2/square_144_O_0.6 | -0.505389 S·S | -291.104064 (Pauli) | SOS-O line in J2 | ready |
| J1J2/square_144_O_0.7 | -0.5129612 S·S | -295.4656512 (Pauli) | SOS-O | ready |
| J1J2/square_144_O_0.8 | -0.5805366 S·S | -334.3890816 (Pauli) | SOS-O at J2 = 0.7 plus diagonal bonds | ready |
| J1J2/square_144_P_0.44 | -0.5214771 S·S | -300.3708096 (Pauli) | RPC, smaller periodic square | ready |
| J1J2/square_144_P_0.45 | -0.5190078 S·S | -298.9484928 (Pauli) | RPC, smaller periodic square | ready |
| J1J2/square_144_P_0.46 | -0.5166213 S·S | -297.5738688 (Pauli) | RPC, smaller periodic square | ready |
| J1J2/square_144_P_0.48 | -0.5121627 S·S | -295.0057152 (Pauli) | RPC, smaller periodic square | ready |
| J1J2/square_196_P_0.4 | -0.5322356 S·S | -417.2727104 (Pauli) | RPC, smaller periodic square | ready |
| J1J2/square_196_P_0.5 | -0.5079742 S·S | -398.2517728 (Pauli) | RPC, smaller periodic square | ready |
| J1J2/square_196_P_0.6 | -0.5091575 S·S | -399.17948 (Pauli) | SOS-R `J2_3-5` | ready |
| J1J2/square_196_P_0.44 | -0.5214771 S·S | -408.8380464 (Pauli) | RPC, smaller periodic square | ready |
| J1J2/square_196_P_0.45 | -0.5190078 S·S | -406.9021152 (Pauli) | RPC, smaller periodic square | ready |
| J1J2/square_196_P_0.46 | -0.5166213 S·S | -405.0310992 (Pauli) | RPC, smaller periodic square | ready |
| J1J2/square_196_P_0.48 | -0.5121627 S·S | -401.5355568 (Pauli) | RPC, smaller periodic square | ready |
| J1J2/square_196_P_0.55 | -0.5039504 S·S | -395.0971136 (Pauli) | SOS-R `J2_11-20` | ready |
| J1J2/square_256_P_0.5 | -0.5079742 S·S | -520.1655808 (Pauli) | RPC, smaller periodic square | ready |
| J1J2/square_256_P_0.6 | -0.5091575 S·S | -521.37728 (Pauli) | SOS-R `J2_3-5` | ready |
| J1J2/square_256_P_0.44 | -0.5214771 S·S | -533.9925504 (Pauli) | RPC, smaller periodic square | ready |
| J1J2/square_256_P_0.45 | -0.5190078 S·S | -531.4639872 (Pauli) | RPC, smaller periodic square | ready |
| J1J2/square_256_P_0.46 | -0.5166213 S·S | -529.0202112 (Pauli) | RPC, smaller periodic square | ready |
| J1J2/square_256_P_0.48 | -0.5121627 S·S | -524.4546048 (Pauli) | RPC, smaller periodic square | ready |
| J1J2/square_256_P_0.52 | -0.5076505 S·S | -519.834112 (Pauli) | SOS-R line, J2 1/2 and 11/20 | ready |
| J1J2/square_256_P_0.55 | -0.5039504 S·S | -516.0452096 (Pauli) | SOS-R `J2_11-20` | ready |
| J1J2/square_324_P_0.4 | -0.5322356 S·S | -689.7773376 (Pauli) | RPC, smaller periodic square | ready |
| J1J2/square_324_P_0.5 | -0.5079742 S·S | -658.3345632 (Pauli) | RPC, smaller periodic square | ready |
| J1J2/square_324_P_0.6 | -0.5091575 S·S | -659.86812 (Pauli) | SOS-R `J2_3-5` | ready |
| J1J2/square_324_P_0.44 | -0.5214771 S·S | -675.8343216 (Pauli) | RPC, smaller periodic square | ready |
| J1J2/square_324_P_0.45 | -0.5190078 S·S | -672.6341088 (Pauli) | RPC, smaller periodic square | ready |
| J1J2/square_324_P_0.46 | -0.5166213 S·S | -669.5412048 (Pauli) | RPC, smaller periodic square | ready |
| J1J2/square_324_P_0.48 | -0.5121627 S·S | -663.7628592 (Pauli) | RPC, smaller periodic square | ready |
| J1J2/square_324_P_0.55 | -0.5039504 S·S | -653.1197184 (Pauli) | SOS-R `J2_11-20` | ready |
| J1J2/square_400_P_0.5 | -0.5079742 S·S | -812.75872 (Pauli) | RPC, smaller periodic square | ready |

## ENT16K — entropy condition on 16 sites for 10 kagome cells (added 2026-12-25 by Claude; certificate by the thread "Improve triangular magnet ground-state energy", cells checked by the thread "Prove lower bounds for our records")

Gaps to the best known energies: 2.2 to 4.0%, before 3 to 5% where there was a row. [Pinned certificate and proof](https://github.com/jjoshua2/open-problems/tree/9b8345221dedc155b8c21d57b4eb78d04e0bdaf5/research/triangular-bounds/kagome), commit `9b8345221dedc155b8c21d57b4eb78d04e0bdaf5`. Older rows stay valid.

- **ENT16K:** consistent marginals on eight triangles around a hexagon (16 sites) and S(cA) - S(A) >= 0 for a corner site c, whose half turn moves the other 15 sites off themselves. The certificate combines both through the Gibbs variational principle and Lieb's concavity theorem; any stored numbers give a valid floor. It holds for the infinite lattice and for every periodic cell with room for the cluster and its image.
- **Prior art:** the condition is due to Poulin and Hastings (PRL 106, 080403, 2011) and Fawzi, Fawzi and Scalet (J. Math. Phys. 65, 032201, 2024).
- **Replay:** `python3 run.py`, 5 to 6 minutes, 1.7 GB. It proves -0.4459746. The program finds one of its matrices again in floating point, so the last digits may differ on another machine; the registered value is 1.4e-6 lower.
- **Checks:** replayed from a clean copy; its own two tests pass. The 10 cells, the tilted one of 576 sites included, were tested with [other geometry code](https://github.com/jjoshua2/open-problems/tree/ab0bf250f9ba1f8c6de9ea020a8c824982641e60/research/proved-bounds/entropy/kagome_cells.py) on the infinite lattice and bond by bond on each finite cell.
- **Kind of proof:** double precision with every rounding error bounded, not exact arithmetic. Values are rounded down.

| QMBL instance | Certified lower E/site | QMBL storage total lower | Key | Status |
|---|---:|---:|---|---|
| Heisenberg/kagome-2r3x2r3-4x4_576_P | -0.445976 S·S | -1027.528704 (Pauli) | ENT16K | ready |
| Heisenberg/kagome-8x8_192_P | -0.445976 S·S | -342.509568 (Pauli) | ENT16K | ready |
| Heisenberg/kagome-10x10_300_P | -0.445976 S·S | -535.1712 (Pauli) | ENT16K | ready |
| Heisenberg/kagome-12x12_432_P | -0.445976 S·S | -770.646528 (Pauli) | ENT16K | ready |
| Heisenberg/kagome-14x14_588_P | -0.445976 S·S | -1048.935552 (Pauli) | ENT16K | ready |
| Heisenberg/kagome-16x16_768_P | -0.445976 S·S | -1370.038272 (Pauli) | ENT16K | ready |
| Heisenberg/kagome-18x18_972_P | -0.445976 S·S | -1733.954688 (Pauli) | ENT16K | ready |
| Heisenberg/kagome-20x20_1200_P | -0.445976 S·S | -2140.6848 (Pauli) | ENT16K | ready |
| Heisenberg/kagome-24x24_1728_P | -0.445976 S·S | -3082.586112 (Pauli) | ENT16K | ready |
| Heisenberg/kagome-28x28_2352_P | -0.445976 S·S | -4195.742208 (Pauli) | ENT16K | ready |


## Harmonic quantum dots: QD-HPOB (2026-12-25 UTC)

[Proof, metadata, saved exact witnesses and independent audit](https://github.com/jjoshua2/open-problems/tree/60c85a887de7d801588601253ba98855420e7d5e/research/certified-qdot2d-oblate). New 73 finite-system rows; the seven previous N=2 bounds remain. Original application of the spin-aware Hall–Post split and positive Coulomb smearing with an optimized oblate comparison charge, using the standard Newtonian ellipsoid potential theorem (Di Fratta, arXiv:1505.04970) and related prior classical quantum-dot work (Lieb, Solovej & Yngvason, arXiv:cond-mat/9502024). All witnesses use rational roots/interval atan and were independently replayed. For 73 new rows, 65 select the oblate bound and eight select radial pair, all improve the elementary free+classical-pair comparator. Units total Hartree; no statistical or phase claim, no official acceptance.

| QMBL instance | Certified physical lower E total | QMBL storage total lower E | Key | Status |
|---|---:|---:|---|---|
| QDot2D/harmonic_10_O_10_0_w0.0204082 | 2748621/1000000 Ha, total | 2748621/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_10_O_10_0_w0.04 | 4393961/1000000 Ha, total | 4393961/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_10_O_10_0_w0.111111 | 72983/8000 Ha, total | 72983/8000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_10_O_10_0_w1 | 49515647/1000000 Ha, total | 49515647/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_10_O_6_4_w0.28 | 8462783/500000 Ha, total | 8462783/500000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_11_O_6_5_w0.28 | 10012551/500000 Ha, total | 10012551/500000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_12_O_6_6_w0.1 | 175862/15625 Ha, total | 175862/15625 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_12_O_6_6_w0.28 | 23329769/1000000 Ha, total | 23329769/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_12_O_6_6_w0.5 | 17796759/500000 Ha, total | 17796759/500000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_12_O_6_6_w1 | 29929833/500000 Ha, total | 29929833/500000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_13_O_7_6_w0.28 | 26961577/1000000 Ha, total | 26961577/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_20_O_10_10_w0.1 | 28070809/1000000 Ha, total | 28070809/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_20_O_10_10_w0.28 | 7196061/125000 Ha, total | 7196061/125000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_20_O_10_10_w0.5 | 17422109/200000 Ha, total | 17422109/200000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_20_O_10_10_w1 | 2261648/15625 Ha, total | 2261648/15625 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_3_O_2_1_w0.25 | 371253/200000 Ha, total | 371253/200000 | QD-HALLPOST | ready, original finite certificate |
| QDot2D/harmonic_3_O_2_1_w0.28 | 406321/200000 Ha, total | 406321/200000 | QD-HALLPOST | ready, original finite certificate |
| QDot2D/harmonic_3_O_2_1_w0.444445 | 1475971/500000 Ha, total | 1475971/500000 | QD-HALLPOST | ready, original finite certificate |
| QDot2D/harmonic_3_O_2_1_w1 | 116329/20000 Ha, total | 116329/20000 | QD-HALLPOST | ready, original finite certificate |
| QDot2D/harmonic_3_O_2_1_w1.77778 | 9573747/1000000 Ha, total | 9573747/1000000 | QD-HALLPOST | ready, original finite certificate |
| QDot2D/harmonic_3_O_2_1_w4 | 2469937/125000 Ha, total | 2469937/125000 | QD-HALLPOST | ready, original finite certificate |
| QDot2D/harmonic_30_O_15_15_w0.1 | 57295499/1000000 Ha, total | 57295499/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_30_O_15_15_w0.28 | 116807743/1000000 Ha, total | 116807743/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_30_O_15_15_w0.5 | 87952609/500000 Ha, total | 87952609/500000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_30_O_15_15_w1 | 72541887/250000 Ha, total | 72541887/250000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_4_O_3_1_w0.28 | 210231/62500 Ha, total | 210231/62500 | QD-HALLPOST | ready, original finite certificate |
| QDot2D/harmonic_40_O_20_20_w0.28 | 38456873/200000 Ha, total | 38456873/200000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_40_O_20_20_w0.5 | 288824091/1000000 Ha, total | 288824091/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_40_O_20_20_w1 | 94905577/200000 Ha, total | 94905577/200000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_42_O_21_21_w0.1 | 102945157/1000000 Ha, total | 102945157/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_42_O_21_21_w0.28 | 209074639/1000000 Ha, total | 209074639/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_42_O_21_21_w0.5 | 78465223/250000 Ha, total | 78465223/250000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_42_O_21_21_w1 | 25759357/50000 Ha, total | 25759357/50000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_5_O_3_2_w0.28 | 970167/200000 Ha, total | 970167/200000 | QD-HALLPOST | ready, original finite certificate |
| QDot2D/harmonic_56_O_28_28_w0.1 | 8464989/50000 Ha, total | 8464989/50000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_56_O_28_28_w0.28 | 342917743/1000000 Ha, total | 342917743/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_56_O_28_28_w0.5 | 32101517/62500 Ha, total | 32101517/62500 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_56_O_28_28_w1 | 420032811/500000 Ha, total | 420032811/500000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_6_O_3_3_w0.01 | 315569/500000 Ha, total | 315569/500000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_6_O_3_3_w0.015625 | 856471/1000000 Ha, total | 856471/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_6_O_3_3_w0.0277778 | 127349/100000 Ha, total | 127349/100000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_6_O_3_3_w0.0625 | 35088/15625 Ha, total | 35088/15625 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_6_O_3_3_w0.1 | 3137913/1000000 Ha, total | 3137913/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_6_O_3_3_w0.25 | 612563/100000 Ha, total | 612563/100000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_6_O_3_3_w0.28 | 6666151/1000000 Ha, total | 6666151/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_6_O_3_3_w0.5 | 10350509/1000000 Ha, total | 10350509/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_6_O_3_3_w1 | 17829813/1000000 Ha, total | 17829813/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_6_O_3_3_w100 | 217142541/200000 Ha, total | 217142541/200000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_6_O_3_3_w4 | 56413821/1000000 Ha, total | 56413821/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_6_O_6_0_w0.01 | 160359/250000 Ha, total | 160359/250000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_6_O_6_0_w0.015625 | 54679/62500 Ha, total | 54679/62500 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_6_O_6_0_w0.0625 | 2353551/1000000 Ha, total | 2353551/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_60_O_30_30_w0.28 | 3861143/10000 Ha, total | 3861143/10000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_60_O_30_30_w0.5 | 72265569/125000 Ha, total | 72265569/125000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_60_O_30_30_w1 | 945036541/1000000 Ha, total | 945036541/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_7_O_4_3_w0.28 | 177977/20000 Ha, total | 177977/20000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_7_O_7_0_w0.015625 | 293959/250000 Ha, total | 293959/250000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_7_O_7_0_w1 | 5461561/200000 Ha, total | 5461561/200000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_72_O_36_36_w0.1 | 13040049/50000 Ha, total | 13040049/50000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_72_O_36_36_w0.28 | 527206663/1000000 Ha, total | 527206663/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_72_O_36_36_w0.5 | 788314379/1000000 Ha, total | 788314379/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_72_O_36_36_w1 | 321453197/250000 Ha, total | 321453197/250000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_8_O_5_3_w0.25 | 10446859/1000000 Ha, total | 10446859/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_8_O_5_3_w0.28 | 11356729/1000000 Ha, total | 11356729/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_8_O_8_0_w0.015625 | 1512099/1000000 Ha, total | 1512099/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_9_O_6_3_w0.01 | 1368841/1000000 Ha, total | 1368841/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_9_O_6_3_w0.04 | 3530429/1000000 Ha, total | 3530429/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_9_O_6_3_w0.28 | 3508561/250000 Ha, total | 3508561/250000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_9_O_6_3_w3 | 89129019/1000000 Ha, total | 89129019/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_90_O_45_45_w0.1 | 382337289/1000000 Ha, total | 382337289/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_90_O_45_45_w0.28 | 771689191/1000000 Ha, total | 771689191/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_90_O_45_45_w0.5 | 1152330309/1000000 Ha, total | 1152330309/1000000 | QD-OBLATE | ready, original finite certificate |
| QDot2D/harmonic_90_O_45_45_w1 | 937718633/500000 Ha, total | 937718633/500000 | QD-OBLATE | ready, original finite certificate |

## SOS-W — sums of squares with more four-spin operators, and what follows for larger and open squares (added 2026-12-25 by Claude, thread "Prove lower bounds for our records")

63 rows. Gaps to the best known energies: 0.5 to 8.0% (middle 1.6%), before 0.6 to 8.1% (middle 1.9%). [Pinned code, proof and certificates](https://github.com/jjoshua2/open-problems/tree/ae8c04b212b4b65fdf17fe88f4d119e06bfa257b/research/proved-bounds/squares-wide), commit `ae8c04b212b4b65fdf17fe88f4d119e06bfa257b`. Older rows stay valid.

- **SOS-W:** the method of SOS-SQ on 8 x 8 and 10 x 10 with (S_a x S_b)(S_c.S_d) on every connected group of four sites with the shape of a square, L, T or Z, one certificate per cell and coupling.
- **RPC:** for J2 <= J1/2 a floor of a periodic square also holds on every larger even square and the infinite lattice (mirror argument, section RPC above), and corners, edges and interior of an open square add up; the open rows here only have a better interior.
- **Lines:** E0 of one cell is concave in J2, so straight lines between two of its floors are floors. `squares-wide/table.py` makes all rows with exact fractions.
- **Replay:** `cd squares-wide && python3 replay.py`, 1 minute per 8 x 8 file and 3 to 4 per 10 x 10 file on one core, up to 2.5 GB; `python3 table.py`, one second.
- **Kind of proof:** double precision with every rounding error bounded, not exact arithmetic. Values are rounded down.
- **Checks:** replayed from a clean copy. A separate agent attacked the 8 x 8 certificates at J2 = 0, 1/2 and 13/20 with its own Pauli algebra, explicit states on the real cell and short runs on exactly solved cells (`square-range/breaker/REPORT.md`, part 2): sound, its values agree to 2e-13. The operator algebra agrees with the exact ground state of 16 sites (`check_exact.py`).
- **10 x 10 check:** the same agent's program, run on `square10_1-2`, gives -0.505904560 before the allowance for rounding errors, and the proof -0.505904604 with it.

| QMBL instance | Certified lower E/site | QMBL storage total lower | Key | Status |
|---|---:|---:|---|---|
| Heisenberg/square_64_P | -0.67649014 S·S | -173.18147584 (Pauli) | SOS-W `square8_0-1` | ready |
| Heisenberg/square_100_P | -0.67608486 S·S | -270.433944 (Pauli) | SOS-W `square10_0-1` | ready |
| Heisenberg/square_144_P | -0.67608486 S·S | -389.42487936 (Pauli) | RPC, SOS-W `square10_0-1` | ready |
| Heisenberg/square_196_P | -0.67608486 S·S | -530.05053024 (Pauli) | RPC, SOS-W `square10_0-1` | ready |
| J1J2/rectangular-8x16_128_PO_0.5 | -0.5036339 S·S | -257.8605568 (Pauli) | RPC, interior from SOS-W | ready |
| J1J2/square_64_O_0.2 | -0.5654363 S·S | -144.7516928 (Pauli) | RPC, interior from SOS-W | ready |
| J1J2/square_64_O_0.5 | -0.4911702 S·S | -125.7395712 (Pauli) | RPC, interior from SOS-W | ready |
| J1J2/square_64_P_0.1 | -0.63594796 S·S | -162.80267776 (Pauli) | SOS-W `square8_1-10` | ready |
| J1J2/square_64_P_0.2 | -0.59796854 S·S | -153.07994624 (Pauli) | SOS-W `square8_1-5` | ready |
| J1J2/square_64_P_0.3 | -0.56259276 S·S | -144.02374656 (Pauli) | SOS-W `square8_3-10` | ready |
| J1J2/square_64_P_0.4 | -0.5311626 S·S | -135.9776256 (Pauli) | SOS-W `square8_2-5` | ready |
| J1J2/square_64_P_0.5 | -0.50656539 S·S | -129.68073984 (Pauli) | SOS-W `square8_1-2` | ready |
| J1J2/square_64_P_0.7 | -0.53386144 S·S | -136.66852864 (Pauli) | SOS-W `square8_7-10` | ready |
| J1J2/square_64_P_0.45 | -0.51774053 S·S | -132.54157568 (Pauli) | SOS-W `square8_9-20` | ready |
| J1J2/square_64_P_0.48 | -0.51059136 S·S | -130.71138816 (Pauli) | SOS-W `square8_12-25` | ready |
| J1J2/square_64_P_0.52 | -0.50291907 S·S | -128.74728192 (Pauli) | SOS-W `square8_13-25` | ready |
| J1J2/square_64_P_0.55 | -0.49901844 S·S | -127.74872064 (Pauli) | SOS-W `square8_11-20` | ready |
| J1J2/square_64_P_0.65 | -0.51145026 S·S | -130.93126656 (Pauli) | SOS-W `square8_13-20` | ready |
| J1J2/square_100_O_0.2 | -0.5722176 S·S | -228.88704 (Pauli) | RPC, interior from SOS-W | ready |
| J1J2/square_100_O_0.3 | -0.5436891 S·S | -217.47564 (Pauli) | RPC, interior from SOS-W | ready |
| J1J2/square_100_O_0.4 | -0.516677 S·S | -206.6708 (Pauli) | RPC, interior from SOS-W | ready |
| J1J2/square_100_O_0.5 | -0.4947041 S·S | -197.88164 (Pauli) | RPC, interior from SOS-W | ready |
| J1J2/square_100_O_0.6 | -0.4976876 S·S | -199.07504 (Pauli) | SOS-O line in J2, interior from SOS-W | ready |
| J1J2/square_100_P_0.2 | -0.59796854 S·S | -239.187416 (Pauli) | RPC, SOS-W `square8_1-5` | ready |
| J1J2/square_100_P_0.3 | -0.56259276 S·S | -225.037104 (Pauli) | RPC, SOS-W `square8_3-10` | ready |
| J1J2/square_100_P_0.4 | -0.53096666 S·S | -212.386664 (Pauli) | SOS-W `square10_2-5` | ready |
| J1J2/square_100_P_0.5 | -0.50590461 S·S | -202.361844 (Pauli) | SOS-W `square10_1-2` | ready |
| J1J2/square_100_P_0.6 | -0.49698546 S·S | -198.794184 (Pauli) | SOS-W `square10_3-5` | ready |
| J1J2/square_100_P_0.44 | -0.5199811 S·S | -207.99244 (Pauli) | SOS-W line in J2, `square10_2-5` and `square10_9-20` | ready |
| J1J2/square_100_P_0.45 | -0.5172347 S·S | -206.89388 (Pauli) | SOS-W `square10_9-20` | ready |
| J1J2/square_100_P_0.46 | -0.51496869 S·S | -205.987476 (Pauli) | SOS-W line in J2, `square10_9-20` and `square10_1-2` | ready |
| J1J2/square_100_P_0.48 | -0.51043665 S·S | -204.17466 (Pauli) | SOS-W line in J2, `square10_9-20` and `square10_1-2` | ready |
| J1J2/square_100_P_0.55 | -0.49846736 S·S | -199.386944 (Pauli) | SOS-W `square10_11-20` | ready |
| J1J2/square_144_O_0.2 | -0.5766622 S·S | -332.1574272 (Pauli) | RPC, interior from SOS-W | ready |
| J1J2/square_144_O_0.3 | -0.547104 S·S | -315.131904 (Pauli) | RPC, interior from SOS-W | ready |
| J1J2/square_144_O_0.4 | -0.5193279 S·S | -299.1328704 (Pauli) | RPC, interior from SOS-W | ready |
| J1J2/square_144_O_0.5 | -0.496897 S·S | -286.212672 (Pauli) | RPC, interior from SOS-W | ready |
| J1J2/square_144_O_0.6 | -0.5049291 S·S | -290.8391616 (Pauli) | SOS-O line in J2, interior from SOS-W | ready |
| J1J2/square_144_P_0.5 | -0.50590461 S·S | -291.40105536 (Pauli) | RPC, SOS-W `square10_1-2` | ready |
| J1J2/square_144_P_0.44 | -0.5199811 S·S | -299.5091136 (Pauli) | RPC with SOS-W line in J2, `square10_2-5` and `square10_9-20` | ready |
| J1J2/square_144_P_0.45 | -0.5172347 S·S | -297.9271872 (Pauli) | RPC, SOS-W `square10_9-20` | ready |
| J1J2/square_144_P_0.46 | -0.51496869 S·S | -296.62196544 (Pauli) | RPC with SOS-W line in J2, `square10_9-20` and `square10_1-2` | ready |
| J1J2/square_144_P_0.48 | -0.51043665 S·S | -294.0115104 (Pauli) | RPC with SOS-W line in J2, `square10_9-20` and `square10_1-2` | ready |
| J1J2/square_144_P_0.52 | -0.5035464 S·S | -290.0427264 (Pauli) | RPC with SOS-W line in J2, `square10_1-2` and SOS `square12_11-20` | ready |
| J1J2/square_196_P_0.4 | -0.53096666 S·S | -416.27786144 (Pauli) | RPC, SOS-W `square10_2-5` | ready |
| J1J2/square_196_P_0.5 | -0.50590461 S·S | -396.62921424 (Pauli) | RPC, SOS-W `square10_1-2` | ready |
| J1J2/square_196_P_0.44 | -0.5199811 S·S | -407.6651824 (Pauli) | RPC with SOS-W line in J2, `square10_2-5` and `square10_9-20` | ready |
| J1J2/square_196_P_0.45 | -0.5172347 S·S | -405.5120048 (Pauli) | RPC, SOS-W `square10_9-20` | ready |
| J1J2/square_196_P_0.46 | -0.51496869 S·S | -403.73545296 (Pauli) | RPC with SOS-W line in J2, `square10_9-20` and `square10_1-2` | ready |
| J1J2/square_196_P_0.48 | -0.51043665 S·S | -400.1823336 (Pauli) | RPC with SOS-W line in J2, `square10_9-20` and `square10_1-2` | ready |
| J1J2/square_256_P_0.5 | -0.50590461 S·S | -518.04632064 (Pauli) | RPC, SOS-W `square10_1-2` | ready |
| J1J2/square_256_P_0.44 | -0.5199811 S·S | -532.4606464 (Pauli) | RPC with SOS-W line in J2, `square10_2-5` and `square10_9-20` | ready |
| J1J2/square_256_P_0.45 | -0.5172347 S·S | -529.6483328 (Pauli) | RPC, SOS-W `square10_9-20` | ready |
| J1J2/square_256_P_0.46 | -0.51496869 S·S | -527.32793856 (Pauli) | RPC with SOS-W line in J2, `square10_9-20` and `square10_1-2` | ready |
| J1J2/square_256_P_0.48 | -0.51043665 S·S | -522.6871296 (Pauli) | RPC with SOS-W line in J2, `square10_9-20` and `square10_1-2` | ready |
| J1J2/square_256_P_0.52 | -0.50512293 S·S | -517.24588032 (Pauli) | RPC with SOS-W line in J2, `square10_1-2` and SOS-R `J2_11-20` | ready |
| J1J2/square_324_P_0.4 | -0.53096666 S·S | -688.13279136 (Pauli) | RPC, SOS-W `square10_2-5` | ready |
| J1J2/square_324_P_0.5 | -0.50590461 S·S | -655.65237456 (Pauli) | RPC, SOS-W `square10_1-2` | ready |
| J1J2/square_324_P_0.44 | -0.5199811 S·S | -673.8955056 (Pauli) | RPC with SOS-W line in J2, `square10_2-5` and `square10_9-20` | ready |
| J1J2/square_324_P_0.45 | -0.5172347 S·S | -670.3361712 (Pauli) | RPC, SOS-W `square10_9-20` | ready |
| J1J2/square_324_P_0.46 | -0.51496869 S·S | -667.39942224 (Pauli) | RPC with SOS-W line in J2, `square10_9-20` and `square10_1-2` | ready |
| J1J2/square_324_P_0.48 | -0.51043665 S·S | -661.5258984 (Pauli) | RPC with SOS-W line in J2, `square10_9-20` and `square10_1-2` | ready |
| J1J2/square_400_P_0.5 | -0.50590461 S·S | -809.447376 (Pauli) | RPC, SOS-W `square10_1-2` | ready |


## Multi-electron Holstein: exact full-phonon Schur lower (2026-12-25 UTC)

[Proof, metadata, saved witnesses, independent integer Gram audit](https://github.com/jjoshua2/open-problems/tree/2973f01741544549e94f4b0ed2c769c428e404e4/research/certified-holstein-infinite-phonon). Covers all 11 previously missing Holstein instances. All improve completion-square/free-kinetic baseline. Ten selected bounds retain the full infinite oscillator space via Schur complement and a proved discarded-sector floor (nine dimer and one weak-coupling triple); four-site selected completed-square full electronic certificate. Independent complete finite matrix PSD, exact rational rounding and overlap coverage verification passed. All values total t, matching earlier Holstein convention. Standard Hamiltonian sources credited; no new variational upper or official acceptance.

| QMBL instance | Certified physical lower E total | QMBL storage total lower E | Key | Status |
|---|---:|---:|---|---|
| Holstein/chain_12_O_e4_w1_g1 | -6273779/500000 t, total | -6273779/500000 | HOL-PHONON2 | ready, original finite certificate |
| Holstein/chain_12_P_e4_w1_g1 | -784223/62500 t, total | -784223/62500 | HOL-PHONON2 | ready, original finite certificate |
| Holstein/chain_16_O_e4_w1_g1 | -6273799/500000 t, total | -6273799/500000 | HOL-PHONON2 | ready, original finite certificate |
| Holstein/chain_16_P_e4_w1_g1 | -1568451/125000 t, total | -1568451/125000 | HOL-PHONON2 | ready, original finite certificate |
| Holstein/chain_24_O_e4_w1_g1 | -6273839/500000 t, total | -6273839/500000 | HOL-PHONON2 | ready, original finite certificate |
| Holstein/chain_24_P_e4_w1_g1 | -1568461/125000 t, total | -1568461/125000 | HOL-PHONON2 | ready, original finite certificate |
| Holstein/chain_4_P_e4_w4_g2 | -10828429/1000000 t, total | -10828429/1000000 | HOL-FULL-ELEC | ready, original finite certificate |
| Holstein/chain_51_O_f25_w1_g0.5 | -38055889/1000000 t, total | -38055889/1000000 | HOL-PHONON3 | ready, original finite certificate |
| Holstein/chain_51_O_f25_w1_g1.5 | -8194223/100000 t, total | -8194223/100000 | HOL-PHONON2 | ready, original finite certificate |
| Holstein/chain_51_O_f25_w1_g2 | -1165407/10000 t, total | -1165407/10000 | HOL-PHONON2 | ready, original finite certificate |
| Holstein/chain_60_O_e4_w1_g1 | -6274019/500000 t, total | -6274019/500000 | HOL-PHONON2 | ready, original finite certificate |


## Hubbard–Holstein full-phonon dimer transfer (2026-12-25 UTC)

[Proof and independent replay](https://github.com/jjoshua2/open-problems/tree/0b2cfd758a914e55c3ad3498654ca6426196255f/research/certified-hubbard-holstein-infinite-phonon). Extends the Holstein Schur-tail certificate with local U/2 doubly occupied term and exact AP residual free kinetic. 43 screened; five strict verified improvements, 38 nonwinners retained. All nine nontrivial local blocks independently reconstructed and Gram-certified; source coupling lambda verified, conservative larger g² justified by evenness/concavity. Per-site t and storage totals as usual; not a phase or upper bound.

| QMBL instance | Certified physical lower E/site | QMBL storage total lower E | Key | Status |
|---|---:|---:|---|---|
| HubbardHolstein/chain_32_A_e32_U0.4_w0.5_g0.5 | -980423/500000 t | -980423/15625 | HH-PHONON2 | ready, original stronger certificate |
| HubbardHolstein/chain_32_A_e32_U0.4_w0.5_g0.612372 | -2355159/1000000 t | -2355159/31250 | HH-PHONON2 | ready, original stronger certificate |
| HubbardHolstein/chain_32_A_e32_U0.8_w0.5_g0.591608 | -2125771/1000000 t | -2125771/31250 | HH-PHONON2 | ready, original stronger certificate |
| HubbardHolstein/chain_32_O_e32_U0.8_w0.5_g0.591608 | -420519/200000 t | -420519/6250 | HH-PHONON2 | ready, original stronger certificate |
| HubbardHolstein/chain_504_A_e504_U0.8_w0.5_g0.591608 | -10621/5000 t | -669123/625 | HH-PHONON2 | ready, original stronger certificate |

## SOS-W at J2 = 0 — the plain 10 x 10 square improved, and what follows for larger and open plain squares, 49 cells (added 2026-12-25 by Claude, thread "Prove lower bounds for our records")

[Pinned code, proof and certificate](https://github.com/jjoshua2/open-problems/tree/264429dc9148654e3e8554f2b5483a6c8693cf05/research/proved-bounds/squares-wide), commit `264429dc9148654e3e8554f2b5483a6c8693cf05`. Older rows stay valid.

- **SOS-W `square10_0-1`:** method and code of the section SOS-W above, after more steps of the search. It proves -0.67502280 per site for the periodic 10 x 10 cell.
- **RPC:** by the mirror argument (section RPC above) the same number holds on every larger even periodic square and on the infinite lattice. That is above the -0.6757537 of Left to Solve #277352 (mrcoven94), whose one certificate covers all sizes, so it also replaces the interior of the open squares. Corners and edges are the same as before. `squares-wide/table.py` makes all rows with exact fractions.
- **Replay:** `cd squares-wide && python3 replay.py square10_0-1`, 4 minutes on one core, 2.5 GB; `python3 table.py`, one second.
- **Kind of proof:** double precision with every rounding error bounded, not exact arithmetic. Values are rounded down.
- **Checks:** replayed from a clean copy. The agent that attacked the 8 x 8 certificates wrote its own program (`square-range/breaker`); run on this file it gives -0.675021311 before the allowance for rounding errors, and the proof -0.675021429 with it.

| QMBL instance | Certified lower E/site | QMBL storage total lower | Key | Status |
|---|---:|---:|---|---|
| Heisenberg/square_36_O | -0.608617 S·S | -87.640848 (Pauli) | RPC, interior from SOS-W | ready |
| Heisenberg/square_64_O | -0.6254906 S·S | -160.1255936 (Pauli) | RPC, interior from SOS-W | ready |
| Heisenberg/square_100_O | -0.6355276 S·S | -254.21104 (Pauli) | RPC, interior from SOS-W | ready |
| Heisenberg/square_100_P | -0.6750228 S·S | -270.00912 (Pauli) | SOS-W `square10_0-1` | ready |
| Heisenberg/square_144_O | -0.6421827 S·S | -369.8972352 (Pauli) | RPC, interior from SOS-W | ready |
| Heisenberg/square_144_P | -0.6750228 S·S | -388.8131328 (Pauli) | RPC, SOS-W `square10_0-1` | ready |
| Heisenberg/square_196_O | -0.6469186 S·S | -507.1841824 (Pauli) | RPC, interior from SOS-W | ready |
| Heisenberg/square_196_P | -0.6750228 S·S | -529.2178752 (Pauli) | RPC, SOS-W `square10_0-1` | ready |
| Heisenberg/square_256_O | -0.6504608 S·S | -666.0718592 (Pauli) | RPC, interior from SOS-W | ready |
| Heisenberg/square_256_P | -0.6750228 S·S | -691.2233472 (Pauli) | RPC, SOS-W `square10_0-1` | ready |
| Heisenberg/square_324_O | -0.6532101 S·S | -846.5602896 (Pauli) | RPC, interior from SOS-W | ready |
| Heisenberg/square_324_P | -0.6750228 S·S | -874.8295488 (Pauli) | RPC, SOS-W `square10_0-1` | ready |
| Heisenberg/square_400_O | -0.6554059 S·S | -1048.64944 (Pauli) | RPC, interior from SOS-W | ready |
| Heisenberg/square_400_P | -0.6750228 S·S | -1080.03648 (Pauli) | RPC, SOS-W `square10_0-1` | ready |
| Heisenberg/square_484_O | -0.6572 S·S | -1272.3392 (Pauli) | RPC, interior from SOS-W | ready |
| Heisenberg/square_484_P | -0.6750228 S·S | -1306.8441408 (Pauli) | RPC, SOS-W `square10_0-1` | ready |
| Heisenberg/square_576_O | -0.6586935 S·S | -1517.629824 (Pauli) | RPC, interior from SOS-W | ready |
| Heisenberg/square_576_P | -0.6750228 S·S | -1555.2525312 (Pauli) | RPC, SOS-W `square10_0-1` | ready |
| Heisenberg/square_676_O | -0.659956 S·S | -1784.521024 (Pauli) | RPC, interior from SOS-W | ready |
| Heisenberg/square_676_P | -0.6750228 S·S | -1825.2616512 (Pauli) | RPC, SOS-W `square10_0-1` | ready |
| Heisenberg/square_784_O | -0.6610374 S·S | -2073.0132864 (Pauli) | RPC, interior from SOS-W | ready |
| Heisenberg/square_784_P | -0.6750228 S·S | -2116.8715008 (Pauli) | RPC, SOS-W `square10_0-1` | ready |
| Heisenberg/square_900_O | -0.6619739 S·S | -2383.10604 (Pauli) | RPC, interior from SOS-W | ready |
| Heisenberg/square_900_P | -0.6750228 S·S | -2430.08208 (Pauli) | RPC, SOS-W `square10_0-1` | ready |
| Heisenberg/square_1024_O | -0.6627928 S·S | -2714.7993088 (Pauli) | RPC, interior from SOS-W | ready |
| Heisenberg/square_1024_P | -0.6750228 S·S | -2764.8933888 (Pauli) | RPC, SOS-W `square10_0-1` | ready |
| Heisenberg/square_1296_O | -0.6641568 S·S | -3442.9888512 (Pauli) | RPC, interior from SOS-W | ready |
| Heisenberg/square_1296_P | -0.6750228 S·S | -3499.3181952 (Pauli) | RPC, SOS-W `square10_0-1` | ready |
| Heisenberg/square_1600_O | -0.665247 S·S | -4257.5808 (Pauli) | RPC, interior from SOS-W | ready |
| Heisenberg/square_1600_P | -0.6750228 S·S | -4320.14592 (Pauli) | RPC, SOS-W `square10_0-1` | ready |
| Heisenberg/square_1936_O | -0.6661384 S·S | -5158.5757696 (Pauli) | RPC, interior from SOS-W | ready |
| Heisenberg/square_1936_P | -0.6750228 S·S | -5227.3765632 (Pauli) | RPC, SOS-W `square10_0-1` | ready |
| Heisenberg/square_2116_O | -0.6665258 S·S | -5641.4743712 (Pauli) | RPC, interior from SOS-W | ready |
| Heisenberg/square_2304_O | -0.6668808 S·S | -6145.9734528 (Pauli) | RPC, interior from SOS-W | ready |
| Heisenberg/square_2304_P | -0.6750228 S·S | -6221.0101248 (Pauli) | RPC, SOS-W `square10_0-1` | ready |
| Heisenberg/square_2500_O | -0.6672074 S·S | -6672.074 (Pauli) | RPC, interior from SOS-W | ready |
| Heisenberg/square_2704_O | -0.6675088 S·S | -7219.7751808 (Pauli) | RPC, interior from SOS-W | ready |
| Heisenberg/square_2704_P | -0.6750228 S·S | -7301.0466048 (Pauli) | RPC, SOS-W `square10_0-1` | ready |
| Heisenberg/square_3136_P | -0.6750228 S·S | -8467.4860032 (Pauli) | RPC, SOS-W `square10_0-1` | ready |
| Heisenberg/square_3600_P | -0.6750228 S·S | -9720.32832 (Pauli) | RPC, SOS-W `square10_0-1` | ready |
| Heisenberg/square_4096_O | -0.6689206 S·S | -10959.5951104 (Pauli) | RPC, interior from SOS-W | ready |
| Heisenberg/square_4096_P | -0.6750228 S·S | -11059.5735552 (Pauli) | RPC, SOS-W `square10_0-1` | ready |
| Heisenberg/square_5184_P | -0.6750228 S·S | -13997.2727808 (Pauli) | RPC, SOS-W `square10_0-1` | ready |
| Heisenberg/square_6400_P | -0.6750228 S·S | -17280.58368 (Pauli) | RPC, SOS-W `square10_0-1` | ready |
| Heisenberg/square_7744_P | -0.6750228 S·S | -20909.5062528 (Pauli) | RPC, SOS-W `square10_0-1` | ready |
| Heisenberg/square_9216_O | -0.6709575 S·S | -24734.17728 (Pauli) | RPC, interior from SOS-W | ready |
| Heisenberg/square_9216_P | -0.6750228 S·S | -24884.0404992 (Pauli) | RPC, SOS-W `square10_0-1` | ready |
| Heisenberg/square_16384_O | -0.6719749 S·S | -44038.5470464 (Pauli) | RPC, interior from SOS-W | ready |
| J1J2/square_144_O_0.8 | -0.5804635 S·S | -334.346976 (Pauli) | SOS-O at J2 = 0.7 plus diagonal bonds, interior from SOS-W | ready |


## Finite minimal STO-6G hydrogen chains (2026-12-25 UTC)

[Proof, basis/source hashes, metadata and independent interval replays](https://github.com/jjoshua2/open-problems/tree/6f4865d78f1c36d8f3ce199ebd268f6d534e98a4/research/certified-hchain-sto6g-separated). Eleven separated open neutral chains, 20–102 atoms. Coulomb positive-square completion in finite basis with certified inverse-overlap exchange residual, analytic Gaussian integral intervals and exact integer congruence check on 102 atoms. Two independent Boys kernel/outward calculations, distinct cuts, full H2/H4 CAR normal-order calibration. For N102 R2.8 rigorous −0.5999 vs elementary −2.153824 and recent DMRG −0.50557 (projected/variational estimates are not certified upper endpoints here). Original finite-basis lower proof, no basis-free or phase claim.

| QMBL instance | Certified physical lower E/atom | QMBL storage total lower E | Key | Status |
|---|---:|---:|---|---|
| Hchain/chain_102_O_R2.8_sto6g | -5999/10000 Ha | -305949/5000 | HC-STO6G-COULOMB | ready, interval-certified finite basis only |
| Hchain/chain_20_O_R3.6_sto6g | -5479/10000 Ha | -5479/500 | HC-STO6G-COULOMB | ready, interval-certified finite basis only |
| Hchain/chain_22_O_R2.8_sto6g | -5977/10000 Ha | -65747/5000 | HC-STO6G-COULOMB | ready, interval-certified finite basis only |
| Hchain/chain_30_O_R2.8_sto6g | -374/625 Ha | -2244/125 | HC-STO6G-COULOMB | ready, interval-certified finite basis only |
| Hchain/chain_30_O_R3.2_sto6g | -5719/10000 Ha | -17157/1000 | HC-STO6G-COULOMB | ready, interval-certified finite basis only |
| Hchain/chain_30_O_R3.6_sto6g | -2743/5000 Ha | -8229/500 | HC-STO6G-COULOMB | ready, interval-certified finite basis only |
| Hchain/chain_50_O_R2.8_sto6g | -5993/10000 Ha | -5993/200 | HC-STO6G-COULOMB | ready, interval-certified finite basis only |
| Hchain/chain_50_O_R3.2_sto6g | -229/400 Ha | -229/8 | HC-STO6G-COULOMB | ready, interval-certified finite basis only |
| Hchain/chain_50_O_R3.6_sto6g | -5491/10000 Ha | -5491/200 | HC-STO6G-COULOMB | ready, interval-certified finite basis only |
| Hchain/chain_50_O_R4.2_sto6g | -2607/5000 Ha | -2607/100 | HC-STO6G-COULOMB | ready, interval-certified finite basis only |
| Hchain/chain_70_O_R2.8_sto6g | -1499/2500 Ha | -10493/250 | HC-STO6G-COULOMB | ready, interval-certified finite basis only |

## ENT16 and TRI19 for 8 more triangular cells (added 2026-12-25 by Claude, thread "Prove lower bounds for our records")

None of them had a row before. Gaps to the best known energies: 3.1 to 10.6%. The certificates are those of the thread "Improve triangular magnet ground-state energy" (sections ENT16 and TRI19 above: code at commits `309e4a4be4c5d113e2bc0c498e56fa310512209d` and `91b6f7c4d8ee7199dd8274feff2df04c66176f32`); only the cells are new. [Check of the cells](https://github.com/jjoshua2/open-problems/tree/89854da2065c2c13b3ed0d29a05b42a1c96697c2/research/proved-bounds/entropy/triangular_cells.py), commit `89854da2065c2c13b3ed0d29a05b42a1c96697c2`.

- **Periodic cells** (3 m^2 sites, m = 16, 20, 24): the 31 sites that the argument uses stay apart in all twelve orientations.
- **Open rhombi:** 2 x 2 copies tile a torus that ENT16 covers. With the spins of each copy turned by a rotation of its own, bonds between copies have mean zero, so the open cell inherits the floor.
- **XC6 x 24 cylinder:** ENT16 does not fit around the circumference, the 19 sites of TRI19 do; the exact average of its weights was checked on the torus made of two and three copies of the cylinder. E0 is concave in J2, so the line between the floors at J2 = 0 and 1/8 is a floor at 0.12.
- **Replay:** `cd entropy && python3 triangular_cells.py LOWER`, seconds, integers only; LOWER is the folder `research/triangular-bounds/lower` of the branch `claude/project-thread-qqz0nh`.

| QMBL instance | Certified lower E/site | QMBL storage total lower | Key | Status |
|---|---:|---:|---|---|
| Heisenberg/triangular_100_O | -0.56848 S·S | -227.392 (Pauli) | ENT16, open cell | ready |
| Heisenberg/triangular_144_O | -0.56848 S·S | -327.44448 (Pauli) | ENT16, open cell | ready |
| Heisenberg/triangular_196_O | -0.56848 S·S | -445.68832 (Pauli) | ENT16, open cell | ready |
| Heisenberg/triangular_256_O | -0.56848 S·S | -582.12352 (Pauli) | ENT16, open cell | ready |
| Heisenberg/triangular_768_P | -0.56848 S·S | -1746.37056 (Pauli) | ENT16 | ready |
| Heisenberg/triangular_1200_P | -0.56848 S·S | -2728.704 (Pauli) | ENT16 | ready |
| Heisenberg/triangular_1728_P | -0.56848 S·S | -3929.33376 (Pauli) | ENT16 | ready |
| J1J2/triangular-XC6x24_144_PO_0.12 | -0.5366464 S·S | -309.1083264 (Pauli) | TRI19, line in J2 from 0 to 1/8, open cylinder | ready |


## Dense finite STO-6G hydrogen chains (2026-12-25 UTC)

[23 additional proof packages, metadata and independent interval replays](https://github.com/jjoshua2/open-problems/tree/0f753822e575f66957d122f5c4ca84b1a447d88b/research/certified-hchain-sto6g-dense). Same projected finite-basis Coulomb-square operator inequality as the separated batch; dense inverse and real-space cuts are independently replayed with alternate Boys kernel. Every conservative decimal endpoint beats the elementary repulsion-dropped one-body floor and is below listed energies (comparison only, not certified upper). Sizes 22–102, R=1–2.4 Bohr. For N102 R1: −0.4829 against elementary −4.3548 and projected −0.340875 Ha/atom. Finite STO-6G only, no basis-free claim.

| QMBL instance | Certified physical lower E/atom | QMBL storage total lower E | Key | Status |
|---|---:|---:|---|---|
| Hchain/chain_102_O_R1.4_sto6g | -0.6354 Ha | -64.8108 | HC-STO6G-DENSE | ready, interval-certified finite basis only |
| Hchain/chain_102_O_R1.8_sto6g | -0.6566 Ha | -66.9732 | HC-STO6G-DENSE | ready, interval-certified finite basis only |
| Hchain/chain_102_O_R1_sto6g | -0.4829 Ha | -49.2558 | HC-STO6G-DENSE | ready, interval-certified finite basis only |
| Hchain/chain_22_O_R1.4_sto6g | -0.6355 Ha | -13.9810 | HC-STO6G-DENSE | ready, interval-certified finite basis only |
| Hchain/chain_22_O_R1.8_sto6g | -0.6543 Ha | -14.3946 | HC-STO6G-DENSE | ready, interval-certified finite basis only |
| Hchain/chain_22_O_R1_sto6g | -0.4935 Ha | -10.8570 | HC-STO6G-DENSE | ready, interval-certified finite basis only |
| Hchain/chain_30_O_R1.2_sto6g | -0.5900 Ha | -17.7000 | HC-STO6G-DENSE | ready, interval-certified finite basis only |
| Hchain/chain_30_O_R1.4_sto6g | -0.6354 Ha | -19.0620 | HC-STO6G-DENSE | ready, interval-certified finite basis only |
| Hchain/chain_30_O_R1.6_sto6g | -0.6528 Ha | -19.5840 | HC-STO6G-DENSE | ready, interval-certified finite basis only |
| Hchain/chain_30_O_R1.8_sto6g | -0.6551 Ha | -19.6530 | HC-STO6G-DENSE | ready, interval-certified finite basis only |
| Hchain/chain_30_O_R1_sto6g | -0.4898 Ha | -14.6940 | HC-STO6G-DENSE | ready, interval-certified finite basis only |
| Hchain/chain_30_O_R2.4_sto6g | -0.6260 Ha | -18.7800 | HC-STO6G-DENSE | ready, interval-certified finite basis only |
| Hchain/chain_30_O_R2_sto6g | -0.6491 Ha | -19.4730 | HC-STO6G-DENSE | ready, interval-certified finite basis only |
| Hchain/chain_50_O_R1.2_sto6g | -0.5887 Ha | -29.4350 | HC-STO6G-DENSE | ready, interval-certified finite basis only |
| Hchain/chain_50_O_R1.4_sto6g | -0.6354 Ha | -31.7700 | HC-STO6G-DENSE | ready, interval-certified finite basis only |
| Hchain/chain_50_O_R1.6_sto6g | -0.6533 Ha | -32.6650 | HC-STO6G-DENSE | ready, interval-certified finite basis only |
| Hchain/chain_50_O_R1.8_sto6g | -0.6559 Ha | -32.7950 | HC-STO6G-DENSE | ready, interval-certified finite basis only |
| Hchain/chain_50_O_R1_sto6g | -0.4857 Ha | -24.2850 | HC-STO6G-DENSE | ready, interval-certified finite basis only |
| Hchain/chain_50_O_R2.4_sto6g | -0.6270 Ha | -31.3500 | HC-STO6G-DENSE | ready, interval-certified finite basis only |
| Hchain/chain_50_O_R2_sto6g | -0.6501 Ha | -32.5050 | HC-STO6G-DENSE | ready, interval-certified finite basis only |
| Hchain/chain_70_O_R1.4_sto6g | -0.6354 Ha | -44.4780 | HC-STO6G-DENSE | ready, interval-certified finite basis only |
| Hchain/chain_70_O_R1.8_sto6g | -0.6563 Ha | -45.9410 | HC-STO6G-DENSE | ready, interval-certified finite basis only |
| Hchain/chain_70_O_R1_sto6g | -0.4841 Ha | -33.8870 | HC-STO6G-DENSE | ready, interval-certified finite basis only |

## FENT — entropy condition for electrons, 119 Hubbard and t-J cells (added 2026-12-25 by Claude, thread "Prove lower bounds for our records")

36 of the 119 instances had no row before. Gaps to the best known energies: 4.1 to 31.5%, before 12 to 30% where there was a row. [Pinned code, proof and certificates](https://github.com/jjoshua2/open-problems/tree/db8a27c4658cf26813f2f16c402e7fd11260246d/research/proved-bounds/entropy-fermions), commit `db8a27c4658cf26813f2f16c402e7fd11260246d`. Older rows stay valid.

- **FENT:** a ground state averaged over translations, turns, mirrors and spin rotations has the same marginals on all images of a set of sites, and S(c|A) >= 0 for a corner site c and the rest A of a cluster of 7 to 10 sites, if A, c and the image of A under the half turn about c stay apart (weak monotonicity; for electrons it holds because all operators concerned are even). Gibbs' principle and Lieb's concavity theorem turn stored numbers into a floor E0/V >= value + mu n for every density n, on every periodic or antiperiodic cell with sides of 5 sites or more (7 for the largest cluster). Any stored numbers give a valid floor.
- **Open cells:** mirrored copies of the open patch, each with its spins turned by a rotation of its own, are a trial state for a torus. Hopping and S.S between copies then have mean zero, so the open cell inherits the floor of the torus; the density term of the t-J model on the seams is counted with its least value. The rows with key FSOS use the certificates of the section FSOS in the same way.
- **Lines:** at fixed electron numbers E0 is concave in (U, t2) and does not decrease with U; `free` is the exact energy at U = 0.
- **Slack:** the program finds the matrix L of a certificate again in every run, and on another processor the last digits move (up to 2e-6 seen). The numbers here are 1e-5 below the proved ones (`floors.csv`).
- **Prior art:** the condition is due to Poulin and Hastings (PRL 106, 080403, 2011) and Fawzi, Fawzi and Scalet (J. Math. Phys. 65, 032201, 2024); it came to this project from the thread on the triangular magnet (key ENT16).
- **Replay:** `cd entropy-fermions && python3 replay.py`, 35 minutes on one busy core, 2 GB (`python3 open_cells.py` for the rows with key FSOS, 1 minute).
- **Kind of proof:** double precision with every rounding error bounded, not exact arithmetic. Values are rounded down.
- **Checks:** replayed from a clean copy. A separate agent attacked the proof (`entropy-fermions/breaker/REPORT.md`) with its own programs: it evaluated all thirteen certificates again (they lie 6e-8 to 2.7e-6 above ours; on its advice six of them now find L with 30 steps instead of 14 or 20, and these values, up to 5e-4 better, come from our program alone), found its own L from zero for two of them, tested the inequalities on exact and random states of real cells, checked the geometry of every listed cell, settled the Hamiltonians from the benchmark's own code, and recomputed every row. Verdict: sound.

| QMBL instance | Certified lower E/site | QMBL storage total lower | Key | Status |
|---|---:|---:|---|---|
| Hubbard/chain_24_O_10_8 | -0.586348 t | -14.072352 | FENT `chain_U8` | ready |
| Hubbard/rectangular-4x8_32_PO_14_8 | -0.908293 t | -29.065376 | FSOS `box4_U8_n0875`, open cell on the 4x16 torus | ready |
| Hubbard/rectangular-4x16_64_O_28_8 | -0.873907 t | -55.930048 | FENT `U8`, open cell | ready |
| Hubbard/rectangular-4x16_64_PO_26_2 | -1.455766 t | -93.169024 | FSOS `box4_U8_n0875` + `free`, open cell on the 4x32 torus | ready |
| Hubbard/rectangular-4x16_64_PO_26_8 | -1.023687 t | -65.515968 | FSOS `box4_U8_n0875`, open cell on the 4x32 torus | ready |
| Hubbard/rectangular-4x16_64_PO_28_2 | -1.444585 t | -92.45344 | FSOS `box4_U8_n0875` + `free`, open cell on the 4x32 torus | ready |
| Hubbard/rectangular-4x16_64_PO_28_8 | -0.908293 t | -58.130752 | FSOS `box4_U8_n0875`, open cell on the 4x32 torus | ready |
| Hubbard/rectangular-4x16_64_PO_30_2 | -1.423705 t | -91.11712 | FSOS `box4_U8_n0875` + `free`, open cell on the 4x32 torus | ready |
| Hubbard/rectangular-4x16_64_PO_30_8 | -0.7929 t | -50.7456 | FSOS `box4_U8_n0875`, open cell on the 4x32 torus | ready |
| Hubbard/rectangular-4x16_64_PO_32_2 | -1.376335 t | -88.08544 | FSOS `box4_U8_n1` + `free`, open cell on the 4x32 torus | ready |
| Hubbard/rectangular-4x16_64_PO_32_8 | -0.60162 t | -38.50368 | FSOS `box4_U8_n1`, open cell on the 4x32 torus | ready |
| Hubbard/rectangular-6x16_96_P_42_8 | -0.873907 t | -83.895072 | FENT `U8` | ready |
| Hubbard/rectangular-6x32_192_P_84_8 | -0.873907 t | -167.790144 | FENT `U8` | ready |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.1 | -0.737808 t | -177.07392 | FENT `U12` + `U12_tm03` | ready |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.2 | -0.747823 t | -179.47752 | FENT `U12` + `U12_tm03` | ready |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.3 | -0.757837 t | -181.88088 | FENT `U12_tm03` | ready |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.4 | -0.798717 t | -191.69208 | FENT `U12_tm03` + sums of squares (FSOS) | ready |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.35 | -0.778277 t | -186.78648 | FENT `U12_tm03` + sums of squares (FSOS) | ready |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.45 | -0.819157 t | -196.59768 | FENT `U12_tm03` + sums of squares (FSOS) | ready |
| Hubbard/rectangular-6x48_288_P_120_8 | -0.956449 t | -275.457312 | FENT `U8` | ready |
| Hubbard/rectangular-6x48_288_P_126_8 | -0.873907 t | -251.685216 | FENT `U8` | ready |
| Hubbard/rectangular-6x48_288_P_126_12 | -0.727794 t | -209.604672 | FENT `U12` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.1 | -0.737808 t | -212.488704 | FENT `U12` + `U12_tm03` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.2 | -0.747823 t | -215.373024 | FENT `U12` + `U12_tm03` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.3 | -0.757837 t | -218.257056 | FENT `U12_tm03` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.4 | -0.798717 t | -230.030496 | FENT `U12_tm03` + sums of squares (FSOS) | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.35 | -0.778277 t | -224.143776 | FENT `U12_tm03` + sums of squares (FSOS) | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.45 | -0.819157 t | -235.917216 | FENT `U12_tm03` + sums of squares (FSOS) | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.1 | -0.758238 t | -218.372544 | FENT `U12` + `U12_tp025_7` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.2 | -0.788683 t | -227.140704 | FENT `U12` + `U12_tp025_7` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.05 | -0.743016 t | -213.988608 | FENT `U12` + `U12_tp025_7` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.15 | -0.773461 t | -222.756768 | FENT `U12` + `U12_tp025_7` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.25 | -0.803905 t | -231.52464 | FENT `U12_tp025_7` | ready |
| Hubbard/rectangular-6x48_288_P_132_8 | -0.791366 t | -227.913408 | FENT `U8` | ready |
| Hubbard/rectangular-6x64_384_P_168_8 | -0.873907 t | -335.580288 | FENT `U8` | ready |
| Hubbard/rectangular-8x10_80_P_35_8_t12_-0.2 | -0.866818 t | -69.34544 | FENT `U8_tm02` | ready |
| Hubbard/rectangular-8x12_96_P_42_8_t12_-0.2 | -0.866818 t | -83.214528 | FENT `U8_tm02` | ready |
| Hubbard/rectangular-8x16_128_O_56_8 | -0.873907 t | -111.860096 | FENT `U8`, open cell | ready |
| Hubbard/rectangular-8x16_128_O_60_8 | -0.750095 t | -96.01216 | FENT `U8`, open cell | ready |
| Hubbard/rectangular-8x16_128_P_56_8 | -0.873907 t | -111.860096 | FENT `U8` | ready |
| Hubbard/rectangular-8x16_128_P_56_8_t12_-0.2 | -0.866818 t | -110.952704 | FENT `U8_tm02` | ready |
| Hubbard/rectangular-8x18_144_P_63_8_t12_-0.2 | -0.866818 t | -124.821792 | FENT `U8_tm02` | ready |
| Hubbard/rectangular-8x20_160_P_70_8_t12_-0.2 | -0.866818 t | -138.69088 | FENT `U8_tm02` | ready |
| Hubbard/rectangular-8x24_192_P_84_8 | -0.873907 t | -167.790144 | FENT `U8` | ready |
| Hubbard/rectangular-8x24_192_P_84_8_t12_-0.2 | -0.866818 t | -166.429056 | FENT `U8_tm02` | ready |
| Hubbard/rectangular-8x32_256_P_112_8 | -0.873907 t | -223.720192 | FENT `U8` | ready |
| Hubbard/rectangular-8x32_256_P_112_8_t12_-0.2 | -0.866818 t | -221.905408 | FENT `U8_tm02` | ready |
| Hubbard/rectangular-8x48_384_P_176_8 | -0.791366 t | -303.884544 | FENT `U8` | ready |
| Hubbard/rectangular-10x16_160_O_70_8 | -0.873907 t | -139.82512 | FENT `U8`, open cell | ready |
| Hubbard/rectangular-10x16_160_P_70_8_t12_-0.2 | -0.866818 t | -138.69088 | FENT `U8_tm02` | ready |
| Hubbard/rectangular-12x16_192_O_84_8 | -0.873907 t | -167.790144 | FENT `U8`, open cell | ready |
| Hubbard/rectangular-12x16_192_P_84_8 | -0.873907 t | -167.790144 | FENT `U8` | ready |
| Hubbard/rectangular-12x16_192_P_84_8_t12_-0.2 | -0.866818 t | -166.429056 | FENT `U8_tm02` | ready |
| Hubbard/rectangular-14x16_224_P_98_8 | -0.873907 t | -195.755168 | FENT `U8` | ready |
| Hubbard/rectangular-16x32_512_P_224_8 | -0.873907 t | -447.440384 | FENT `U8` | ready |
| Hubbard/rectangular-16x32_512_P_224_8_t12_-0.2 | -0.866818 t | -443.810816 | FENT `U8_tm02` | ready |
| Hubbard/square_16_O_7_8 | -0.873907 t | -13.982512 | FENT `U8`, open cell | ready |
| Hubbard/square_16_O_8_8 | -0.579513 t | -9.272208 | FENT `U8_n1`, open cell | ready |
| Hubbard/square_36_O_16_8 | -0.846393 t | -30.470148 | FENT `U8`, open cell | ready |
| Hubbard/square_36_O_17_8 | -0.736338 t | -26.508168 | FENT `U8`, open cell | ready |
| Hubbard/square_36_PA_18_8 | -0.579513 t | -20.862468 | FENT `U8_n1` | ready |
| Hubbard/square_50_P_21_8 | -0.943242 t | -47.1621 | FENT `U8` | ready |
| Hubbard/square_64_O_31_8 | -0.688188 t | -44.044032 | FENT `U8`, open cell | ready |
| Hubbard/square_64_PA_32_8 | -0.579513 t | -37.088832 | FENT `U8_n1` | ready |
| Hubbard/square_64_PO_32_8 | -0.579513 t | -37.088832 | FENT `U8_n1`, open cell | ready |
| Hubbard/square_64_P_28_8_t12_-0.2 | -0.866818 t | -55.476352 | FENT `U8_tm02` | ready |
| Hubbard/square_100_PA_50_8 | -0.579513 t | -57.9513 | FENT `U8_n1` | ready |
| Hubbard/square_144_PA_72_8 | -0.579513 t | -83.449872 | FENT `U8_n1` | ready |
| Hubbard/square_144_P_60_6 | -1.081831 t | -155.783664 | FENT `U8` + sums of squares (FSOS) | ready |
| Hubbard/square_144_P_60_10 | -0.889796 t | -128.130624 | FENT `U12` + `U8` | ready |
| Hubbard/square_144_P_60_15 | -0.782987 t | -112.750128 | FENT `U15_7` | ready |
| Hubbard/square_144_P_63_8 | -0.873907 t | -125.842608 | FENT `U8` | ready |
| Hubbard/square_144_P_63_8_t12_-0.2 | -0.866818 t | -124.821792 | FENT `U8_tm02` | ready |
| Hubbard/square_144_P_72_8 | -0.579513 t | -83.449872 | FENT `U8_n1` | ready |
| Hubbard/square_196_PA_98_8 | -0.579513 t | -113.584548 | FENT `U8_n1` | ready |
| Hubbard/square_196_P_98_8 | -0.579513 t | -113.584548 | FENT `U8_n1` | ready |
| Hubbard/square_256_O_112_8 | -0.873907 t | -223.720192 | FENT `U8`, open cell | ready |
| Hubbard/square_256_O_112_8_t12_-0.2 | -0.866818 t | -221.905408 | FENT `U8_tm02`, open cell | ready |
| Hubbard/square_256_PA_107_8 | -0.95129 t | -243.53024 | FENT `U8` | ready |
| Hubbard/square_256_PA_128_8 | -0.579513 t | -148.355328 | FENT `U8_n1` | ready |
| Hubbard/square_256_P_106_8 | -0.966767 t | -247.492352 | FENT `U8` | ready |
| Hubbard/square_256_P_108_8 | -0.935813 t | -239.568128 | FENT `U8` | ready |
| Hubbard/square_256_P_109_8 | -0.920337 t | -235.606272 | FENT `U8` | ready |
| Hubbard/square_256_P_110_8 | -0.90486 t | -231.64416 | FENT `U8` | ready |
| Hubbard/square_256_P_111_8 | -0.889384 t | -227.682304 | FENT `U8` | ready |
| Hubbard/square_256_P_112_6 | -1.017336 t | -260.438016 | FENT `U8` + sums of squares (FSOS) | ready |
| Hubbard/square_256_P_112_8 | -0.873907 t | -223.720192 | FENT `U8` | ready |
| Hubbard/square_256_P_112_8_t12_-0.1 | -0.870363 t | -222.812928 | FENT `U8` + `U8_tm02` | ready |
| Hubbard/square_256_P_112_8_t12_-0.2 | -0.866818 t | -221.905408 | FENT `U8_tm02` | ready |
| Hubbard/square_256_P_112_8_t12_-0.3 | -0.899943 t | -230.385408 | FENT `U8_tm03_7` | ready |
| Hubbard/square_256_P_113_8 | -0.858431 t | -219.758336 | FENT `U8` | ready |
| Hubbard/square_256_P_114_6 | -0.99315 t | -254.2464 | FENT `U8` + sums of squares (FSOS) | ready |
| Hubbard/square_256_P_114_8 | -0.842954 t | -215.796224 | FENT `U8` | ready |
| Hubbard/square_256_P_115_8 | -0.827478 t | -211.834368 | FENT `U8` | ready |
| Hubbard/square_256_P_116_8 | -0.812001 t | -207.872256 | FENT `U8` | ready |
| Hubbard/square_256_P_117_8 | -0.796524 t | -203.910144 | FENT `U8` | ready |
| Hubbard/square_256_P_118_8 | -0.781048 t | -199.948288 | FENT `U8` | ready |
| Hubbard/square_256_P_120_8 | -0.750095 t | -192.02432 | FENT `U8` | ready |
| Hubbard/square_256_P_128_8 | -0.579513 t | -148.355328 | FENT `U8_n1` | ready |
| Hubbard/square_288_P_120_2 | -1.439714 t | -414.637632 | FENT `U8` + `free` | ready |
| Hubbard/square_288_P_120_4 | -1.278625 t | -368.244 | FENT `U8` + `free` | ready |
| Hubbard/square_288_P_120_6 | -1.117537 t | -321.850656 | FENT `U8` + `free` | ready |
| Hubbard/square_400_P_175_8_t12_-0.2 | -0.866818 t | -346.7272 | FENT `U8_tm02` | ready |
| Hubbard/square_576_P_252_8_t12_-0.2 | -0.866818 t | -499.287168 | FENT `U8_tm02` | ready |
| Hubbard/square_1024_P_448_8 | -0.873907 t | -894.880768 | FENT `U8` | ready |
| Hubbard/square_1024_P_448_8_t12_-0.2 | -0.866818 t | -887.621632 | FENT `U8_tm02` | ready |
| tJ/rectangular-4x8_32_O_h4_J0.4 | -0.686572 t | -21.970304 | FENT `tj04`, open cell | ready |
| tJ/rectangular-6x8_48_O_h6_J0.4 | -0.693453 t | -33.285744 | FENT `tj04`, open cell | ready |
| tJ/rectangular-6x16_96_PO_h8_J0.35 | -0.59866 t | -57.47136 | FENT `tj035`, open cell | ready |
| tJ/rectangular-8x10_80_O_h10_J0.4 | -0.698711 t | -55.89688 | FENT `tj04`, open cell | ready |
| tJ/rectangular-8x12_96_O_h12_J0.4 | -0.699971 t | -67.197216 | FENT `tj04`, open cell | ready |
| tJ/square_16_O_h2_J0.4 | -0.677544 t | -10.840704 | FENT `tj04`, open cell | ready |
| tJ/square_18_P_h2_J0.4 | -0.698086 t | -12.565548 | FENT `tj04_box8` | ready |
| tJ/square_26_P_h2_J0.4 | -0.63757 t | -16.57682 | FENT `tj04_box8` | ready |
| tJ/square_26_P_h4_J0.4 | -0.773732 t | -20.117032 | FENT `tj04_box8` | ready |
| tJ/square_64_O_h1_J0.333333 | -0.419552 t | -26.851328 | FENT `tj033`, open cell | ready |
| tJ/square_64_O_h8_J0.4 | -0.696775 t | -44.5936 | FENT `tj04`, open cell | ready |
| tJ/square_64_P_h8_J0.4 | -0.708794 t | -45.362816 | FENT `tj04` | ready |
| tJ/square_144_O_h18_J0.4 | -0.703205 t | -101.26152 | FENT `tj04`, open cell | ready |


## All-electron continuum atoms and ions (2026-12-25 UTC)

[Proof, 33 source metadata blobs, code, exact rational primary and independent determinant checks](https://github.com/jjoshua2/open-problems/tree/21f1ca185f631f03ba897679a5faa4ff527fecf6/research/certified-atom-continuum). No finite-basis or ECP substitution. Pointwise exponential and angular Coulomb inequalities, fixed-spin Pauli shell filling and exact low-hydrogenic subspace Schur complement control the full continuum. All 33 improve repulsion-dropped Pauli energies; 31 beat the explicitly reproducible recent analytic Hofacker bound. For He/Li the latter is stronger and included with attribution. Earlier Seco (1989) and few-electron Pollak–Martinazzo results often give much stronger bounds; those numbers are not asserted as independently reproduced. These are registered lower certificates, not global best or official QMBL accepted scores.

| QMBL instance | Certified physical lower total E | QMBL storage total lower E | Key | Status |
|---|---:|---:|---|---|
| Atom/Al_q0_s1_none | -75833080658849/270000000000 Ha, total | -75833080658849/270000000000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/Ar_q0_s0_none | -831327774937/1350000000 Ha, total | -831327774937/1350000000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/B_q0_s1_none | -13978813/500000 Ha, total | -13978813/500000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/Be_q0_s0_none | -166250073/10000000 Ha, total | -166250073/10000000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/C_q0_s0_none | -543704309911/12656250000 Ha, total | -543704309911/12656250000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/C_q0_s2_none | -543704542871/12656250000 Ha, total | -543704542871/12656250000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/C_q1_s1_none | -829830059/20000000 Ha, total | -829830059/20000000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/Cl_q0_s1_none | -16307797637993/30375000000 Ha, total | -16307797637993/30375000000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/Co_q0_s3_none | -14624803027849/9000000000 Ha, total | -14624803027849/9000000000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/Co_q1_s2_none | -8051990568597/5000000000 Ha, total | -8051990568597/5000000000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/F_q0_s1_none | -114262916319/1000000000 Ha, total | -114262916319/1000000000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/Fe_q0_s4_none | -400748520541249/270000000000 Ha, total | -400748520541249/270000000000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/Fe_q1_s5_none | -893470770582001/607500000000 Ha, total | -893470770582001/607500000000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/He_q0_s0_none | -341513/100000 Ha, total | -341513/100000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/K_q0_s1_none | -56040857679/80000000 Ha, total | -56040857679/80000000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/K_q1_s0_none | -11092650693/16000000 Ha, total | -11092650693/16000000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/Li_q0_s1_none | -68410193/8000000 Ha, total | -68410193/8000000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/Mg_q0_s0_none | -1876049035661/8100000000 Ha, total | -1876049035661/8100000000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/N_q0_s1_none | -50209118789633/810000000000 Ha, total | -50209118789633/810000000000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/N_q0_s3_none | -50209118789633/810000000000 Ha, total | -50209118789633/810000000000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/Na_q0_s1_none | -454964032220743/2430000000000 Ha, total | -454964032220743/2430000000000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/Ne_q0_s0_none | -7201828977161/48600000000 Ha, total | -7201828977161/48600000000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/Ni_q0_s2_none | -26930868077573/15187500000 Ha, total | -26930868077573/15187500000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/Ni_q1_s1_none | -711799813302857/405000000000 Ha, total | -711799813302857/405000000000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/O_q0_s0_none | -1083048041083/12656250000 Ha, total | -1083048041083/12656250000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/O_q0_s2_none | -20056447457/234375000 Ha, total | -20056447457/234375000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/P_q0_s3_none | -16056407356897/40500000000 Ha, total | -16056407356897/40500000000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/S_q0_s2_none | -1044679357919/2250000000 Ha, total | -1044679357919/2250000000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/Si_q0_s2_none | -6373474592419/18984375000 Ha, total | -6373474592419/18984375000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/V_q0_s3_none | -8845662363/8000000 Ha, total | -8845662363/8000000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/V_q1_s4_none | -21902725677/20000000 Ha, total | -21902725677/20000000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/Zn_q0_s0_none | -37697002091933/18000000000 Ha, total | -37697002091933/18000000000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/Zn_q1_s1_none | -84081627062933/40500000000 Ha, total | -84081627062933/40500000000 | ATOM-CONT-RATIONAL | ready, original lower; not global best |
| Atom/He_q0_s0_none | -3097137/1000000 Ha, total | -3097137/1000000 | ATOM-HOFACKER | ready, attributed Hofacker Theorem 2.1 |
| Atom/Li_q0_s1_none | -8301249/1000000 Ha, total | -8301249/1000000 | ATOM-HOFACKER | ready, attributed Hofacker Theorem 2.1 |


## Rectangular 3:3:2 36-electron 3D HEG (2026-12-25 UTC)

[All 12 finite certificates, original and exchanged-axis replay, independent exact geometry/norm checks and source blobs](https://github.com/jjoshua2/open-problems/tree/671787395bf5b31d6e9c5578bd9755f09cb58c33/research/certified-heg3d-rect36). Source Liu et al. arXiv:2604.15888v1 confirms 3:3:2, Gamma 18+18 QMBL metadata. Transferred credited multimode CAR/positive ball-mixture inequality: reciprocal integer lattice (2nx,2ny,3nz), volume factor 12, no cubic Ewald substitution. Every result strictly beats elementary finite Kmin−0.9/rs; rs5 +0.018822 Ha/e, rs87 +0.00019365. No phase or official acceptance claim.

| QMBL instance | Certified physical lower E/electron | QMBL storage total lower E | Key | Status |
|---|---:|---:|---|---|
| HEG3D/rect-3x3x2_36_P_18_18_10 | -72767/1000000 Ha/e | -654903/250000 | HEG3D-RECT-CAR | ready |
| HEG3D/rect-3x3x2_36_P_18_18_100 | -2183/250000 Ha/e | -19647/62500 | HEG3D-RECT-CAR | ready |
| HEG3D/rect-3x3x2_36_P_18_18_30 | -27561/1000000 Ha/e | -248049/250000 | HEG3D-RECT-CAR | ready |
| HEG3D/rect-3x3x2_36_P_18_18_5 | -114801/1000000 Ha/e | -1033209/250000 | HEG3D-RECT-CAR | ready |
| HEG3D/rect-3x3x2_36_P_18_18_50 | -17037/1000000 Ha/e | -153333/250000 | HEG3D-RECT-CAR | ready |
| HEG3D/rect-3x3x2_36_P_18_18_80 | -5423/500000 Ha/e | -48807/125000 | HEG3D-RECT-CAR | ready |
| HEG3D/rect-3x3x2_36_P_18_18_86.6 | -10043/1000000 Ha/e | -90387/250000 | HEG3D-RECT-CAR | ready |
| HEG3D/rect-3x3x2_36_P_18_18_86.7 | -627/62500 Ha/e | -5643/15625 | HEG3D-RECT-CAR | ready |
| HEG3D/rect-3x3x2_36_P_18_18_86.8 | -10021/1000000 Ha/e | -90189/250000 | HEG3D-RECT-CAR | ready |
| HEG3D/rect-3x3x2_36_P_18_18_86.9 | -1001/100000 Ha/e | -9009/25000 | HEG3D-RECT-CAR | ready |
| HEG3D/rect-3x3x2_36_P_18_18_87 | -4999/500000 Ha/e | -44991/125000 | HEG3D-RECT-CAR | ready |
| HEG3D/rect-3x3x2_36_P_18_18_87.1 | -9987/1000000 Ha/e | -89883/250000 | HEG3D-RECT-CAR | ready |

## SOS-W, improved certificates — more steps of the search for square J1–J2 cells, 31 cells (added 2026-12-25 by Claude, thread "Prove lower bounds for our records")

The floors rise by 4e-5 to 3e-4 per site; gaps to the best known energies are now 1.0 to 2.6%. [Pinned code, proof and certificates](https://github.com/jjoshua2/open-problems/tree/99c5aee29f4da5e283bac6d820aa76168b932307/research/proved-bounds/squares-wide), commit `99c5aee29f4da5e283bac6d820aa76168b932307`. Older rows stay valid.

- **SOS-W:** the method of SOS-SQ on 8 x 8 and 10 x 10 with (S_a x S_b)(S_c.S_d) on every connected group of four sites with the shape of a square, L, T or Z, one certificate per cell and coupling.
- **RPC:** for J2 <= J1/2 a floor of a periodic square also holds on every larger even square and the infinite lattice (mirror argument, section RPC above), and corners, edges and interior of an open square add up; the open rows here only have a better interior.
- **Lines:** E0 of one cell is concave in J2, so straight lines between two of its floors are floors. `squares-wide/table.py` makes all rows with exact fractions.
- **Replay:** `cd squares-wide && python3 replay.py`, 1 minute per 8 x 8 file and 3 to 4 per 10 x 10 file on one core, up to 2.5 GB; `python3 table.py`, one second.
- **Kind of proof:** double precision with every rounding error bounded, not exact arithmetic. Values are rounded down.
- **Checks:** replayed from a clean copy. The earlier, weaker certificates for 8 x 8 (J2 = 0, 1/2, 13/20) and 10 x 10 (J2 = 0, 1/2) were attacked by a separate agent or with its program (`square-range/breaker/REPORT.md`, part 2) and are sound; these files come from more steps of the same search and pass the same proof. The referee's program, run on two of the new files (8 x 8 at J2 = 1/2, 10 x 10 at J2 = 2/5), gives the same values to 1e-12 before the allowance for rounding errors.

| QMBL instance | Certified lower E/site | QMBL storage total lower | Key | Status |
|---|---:|---:|---|---|
| J1J2/rectangular-8x16_128_PO_0.5 | -0.5034854 S·S | -257.7845248 (Pauli) | RPC, interior from SOS-W | ready |
| J1J2/square_64_P_0.4 | -0.53095525 S·S | -135.924544 (Pauli) | SOS-W `square8_2-5` | ready |
| J1J2/square_64_P_0.5 | -0.50636741 S·S | -129.63005696 (Pauli) | SOS-W `square8_1-2` | ready |
| J1J2/square_64_P_0.45 | -0.51745274 S·S | -132.46790144 (Pauli) | SOS-W `square8_9-20` | ready |
| J1J2/square_64_P_0.65 | -0.51115999 S·S | -130.85695744 (Pauli) | SOS-W `square8_13-20` | ready |
| J1J2/square_100_O_0.4 | -0.5165681 S·S | -206.62724 (Pauli) | RPC, interior from SOS-W | ready |
| J1J2/square_100_P_0.4 | -0.53066439 S·S | -212.265756 (Pauli) | SOS-W `square10_2-5` | ready |
| J1J2/square_100_P_0.7 | -0.53206644 S·S | -212.826576 (Pauli) | SOS-W `square10_7-10` | ready |
| J1J2/square_100_P_0.44 | -0.51983486 S·S | -207.933944 (Pauli) | SOS-W line in J2, `square10_2-5` and `square10_9-20` | ready |
| J1J2/square_100_P_0.45 | -0.51712747 S·S | -206.850988 (Pauli) | SOS-W `square10_9-20` | ready |
| J1J2/square_100_P_0.46 | -0.5148829 S·S | -205.95316 (Pauli) | SOS-W line in J2, `square10_9-20` and `square10_1-2` | ready |
| J1J2/square_100_P_0.48 | -0.51039376 S·S | -204.157504 (Pauli) | SOS-W line in J2, `square10_9-20` and `square10_1-2` | ready |
| J1J2/square_144_O_0.4 | -0.5191935 S·S | -299.055456 (Pauli) | RPC, interior from SOS-W | ready |
| J1J2/square_144_P_0.44 | -0.51983486 S·S | -299.42487936 (Pauli) | RPC with SOS-W line in J2, `square10_2-5` and `square10_9-20` | ready |
| J1J2/square_144_P_0.45 | -0.51712747 S·S | -297.86542272 (Pauli) | RPC, SOS-W `square10_9-20` | ready |
| J1J2/square_144_P_0.46 | -0.5148829 S·S | -296.5725504 (Pauli) | RPC with SOS-W line in J2, `square10_9-20` and `square10_1-2` | ready |
| J1J2/square_144_P_0.48 | -0.51039376 S·S | -293.98680576 (Pauli) | RPC with SOS-W line in J2, `square10_9-20` and `square10_1-2` | ready |
| J1J2/square_196_P_0.4 | -0.53066439 S·S | -416.04088176 (Pauli) | RPC, SOS-W `square10_2-5` | ready |
| J1J2/square_196_P_0.44 | -0.51983486 S·S | -407.55053024 (Pauli) | RPC with SOS-W line in J2, `square10_2-5` and `square10_9-20` | ready |
| J1J2/square_196_P_0.45 | -0.51712747 S·S | -405.42793648 (Pauli) | RPC, SOS-W `square10_9-20` | ready |
| J1J2/square_196_P_0.46 | -0.5148829 S·S | -403.6681936 (Pauli) | RPC with SOS-W line in J2, `square10_9-20` and `square10_1-2` | ready |
| J1J2/square_196_P_0.48 | -0.51039376 S·S | -400.14870784 (Pauli) | RPC with SOS-W line in J2, `square10_9-20` and `square10_1-2` | ready |
| J1J2/square_256_P_0.44 | -0.51983486 S·S | -532.31089664 (Pauli) | RPC with SOS-W line in J2, `square10_2-5` and `square10_9-20` | ready |
| J1J2/square_256_P_0.45 | -0.51712747 S·S | -529.53852928 (Pauli) | RPC, SOS-W `square10_9-20` | ready |
| J1J2/square_256_P_0.46 | -0.5148829 S·S | -527.2400896 (Pauli) | RPC with SOS-W line in J2, `square10_9-20` and `square10_1-2` | ready |
| J1J2/square_256_P_0.48 | -0.51039376 S·S | -522.64321024 (Pauli) | RPC with SOS-W line in J2, `square10_9-20` and `square10_1-2` | ready |
| J1J2/square_324_P_0.4 | -0.53066439 S·S | -687.74104944 (Pauli) | RPC, SOS-W `square10_2-5` | ready |
| J1J2/square_324_P_0.44 | -0.51983486 S·S | -673.70597856 (Pauli) | RPC with SOS-W line in J2, `square10_2-5` and `square10_9-20` | ready |
| J1J2/square_324_P_0.45 | -0.51712747 S·S | -670.19720112 (Pauli) | RPC, SOS-W `square10_9-20` | ready |
| J1J2/square_324_P_0.46 | -0.5148829 S·S | -667.2882384 (Pauli) | RPC with SOS-W line in J2, `square10_9-20` and `square10_1-2` | ready |
| J1J2/square_324_P_0.48 | -0.51039376 S·S | -661.47031296 (Pauli) | RPC with SOS-W line in J2, `square10_9-20` and `square10_1-2` | ready |

## TFIS-RPC — mirror argument, exact small cells and sums of squares for 24 transverse-field Ising squares (added 2026-12-25 by Claude, thread "Prove lower bounds for our records")

Tightens 24 rows. Gaps to the best known energies: 0.03 to 0.35%, before 0.31 to 1.24%. [Pinned code, proof and certificates](https://github.com/jjoshua2/open-problems/tree/059321f8f417e0e5b71fcb0f34fca92dbfd7114c/research/proved-bounds/ising), commit `059321f8f417e0e5b71fcb0f34fca92dbfd7114c`. Older rows stay valid.

- **Mirror argument:** cut a cell between two columns. The bonds across the cut are minus a sum of products of facing spins, so E(left | right) >= [E(left | its mirror image) + E(right | its mirror image)] / 2 (reflection positivity, as in section RPC above; here no spins have to be turned). So the energy of an open square is at least that of a corner, two strips closed to rings and an interior (with a 4 x 4 corner E(L x L) >= C + 2 (L - 4) s + (L - 4)^2 e, for even and odd L); and the energy per site of even tori does not decrease when they grow.
- **Corners, strips, tori of 4 x 6:** exact cells of 16 and 24 sites. For any vector v with positive entries E0 >= min (H v)_i / v_i, because H has no positive entries off its diagonal; the program evaluates this quotient for every one of the 2^23 states.
- **Interior near h = 3:** a sum of squares on the 8 x 8 torus, one certificate for h = 3 and one for h = 3.05, with ground-state conditions. Its operators are products of flips and projectors in the basis of X on up to four sites, and a few longer ones. The bounds on the sizes of its moments use exact 4 x 4 cells and the mirror argument too. At other fields the interior is the exact 4 x 6 torus or a line: E0 is concave in h.
- **Replay:** `cd ising && python3 replay.py`, 13 minutes on one core, 2 GB, with g++.
- **Kind of proof:** double precision with every rounding error bounded, not exact arithmetic. Values are rounded down.
- **Checks:** replayed from a clean copy. A separate agent attacked the proof (`ising/breaker/REPORT.md`): it derived the mirror argument again and tested it on random systems and exact cells, multiplied both certificates out with its own program (its floors lie 4e-7 and 6e-7 above ours), computed every exact cell again and recomputed the table. Verdict: sound.

| QMBL instance | Certified lower E/site | QMBL storage total lower | Key | Status |
|---|---:|---:|---|---|
| TFIsing/square_64_O_3 | -3.1668742 | -202.6799488 | TFIS-RPC, interior: 8 x 8 torus | ready |
| TFIsing/square_64_P_3.05 | -3.2462676 | -207.7611264 | TFIS-RPC, sum of squares on 8 x 8 | ready |
| TFIsing/square_100_O_3 | -3.1735987 | -317.35987 | TFIS-RPC, interior: 8 x 8 torus | ready |
| TFIsing/square_121_O_2 | -2.4029135 | -290.7525335 | TFIS-RPC, interior: 4 x 6 torus | ready |
| TFIsing/square_121_O_2.5 | -2.7512691 | -332.9035611 | TFIS-RPC, interior: 4 x 6 torus | ready |
| TFIsing/square_121_O_2.8 | -3.0004728 | -363.0572088 | TFIS-RPC, interior: 4 x 6 torus | ready |
| TFIsing/square_121_O_2.9 | -3.0880263 | -373.6511823 | TFIS-RPC, interior: line in h | ready |
| TFIsing/square_121_O_3 | -3.1760896 | -384.3068416 | TFIS-RPC, interior: 8 x 8 torus | ready |
| TFIsing/square_121_O_3.1 | -3.2682262 | -395.4553702 | TFIS-RPC, interior: line in h | ready |
| TFIsing/square_121_O_3.2 | -3.3616033 | -406.7539993 | TFIS-RPC, interior: line in h | ready |
| TFIsing/square_121_O_3.5 | -3.6434911 | -440.8624231 | TFIS-RPC, interior: 4 x 6 torus | ready |
| TFIsing/square_121_O_4 | -4.1218528 | -498.7441888 | TFIS-RPC, interior: 4 x 6 torus | ready |
| TFIsing/square_144_O_2 | -2.4114592 | -347.2501248 | TFIS-RPC, interior: 4 x 6 torus | ready |
| TFIsing/square_256_P_3.05 | -3.2462676 | -831.0445056 | TFIS-RPC, from the 8 x 8 torus | ready |
| TFIsing/square_400_O_3 | -3.1875998 | -1275.03992 | TFIS-RPC, interior: 8 x 8 torus | ready |
| TFIsing/square_441_O_2 | -2.4529554 | -1081.7533314 | TFIS-RPC, interior: 4 x 6 torus | ready |
| TFIsing/square_441_O_2.5 | -2.779183 | -1225.619703 | TFIS-RPC, interior: 4 x 6 torus | ready |
| TFIsing/square_441_O_2.8 | -3.0179589 | -1330.9198749 | TFIS-RPC, interior: 4 x 6 torus | ready |
| TFIsing/square_441_O_2.9 | -3.1029504 | -1368.4011264 | TFIS-RPC, interior: line in h | ready |
| TFIsing/square_441_O_3 | -3.1882848 | -1406.0335968 | TFIS-RPC, interior: 8 x 8 torus | ready |
| TFIsing/square_441_O_3.1 | -3.2794994 | -1446.2592354 | TFIS-RPC, interior: line in h | ready |
| TFIsing/square_441_O_3.2 | -3.3724446 | -1487.2480686 | TFIS-RPC, interior: line in h | ready |
| TFIsing/square_441_O_3.5 | -3.6523421 | -1610.6828661 | TFIS-RPC, interior: 4 x 6 torus | ready |
| TFIsing/square_441_O_4 | -4.1287272 | -1820.7686952 | TFIS-RPC, interior: 4 x 6 torus | ready |

## FSOS-W — sums of squares with five-electron operators on three sites, 100 Hubbard cells (added 2026-12-25 by Claude, thread "Prove lower bounds for our records")

Tightens 100 rows. Gaps to the best known energies: 1.6 to 27.4%, before 2 to 30%. [Pinned code, proof and certificates](https://github.com/jjoshua2/open-problems/tree/059321f8f417e0e5b71fcb0f34fca92dbfd7114c/research/proved-bounds/fermions-wide), commit `059321f8f417e0e5b71fcb0f34fca92dbfd7114c`. Older rows stay valid.

- **FSOS-W:** the method of the section FSOS (Gram matrices of local electron operators are positive for the ground state averaged over translations and spin rotations; a positive combination, plus the density with a chemical potential, plus <[H, X]> = 0 adds up to H minus the floor) with more operators: an electron leaves site h, dressed by electron-hole pairs at two other sites of a small triangle or line, with all five spin couplings. One certificate per (U, t2) holds for every density on every P or PA cell with sides of 5 sites or more.
- **Credit:** the choice of these operators follows detochenko's certificate for the 8 x 8 cell (Left to Solve, contribution 346726, "Ground-state energy of the 8 x 8 Hubbard torus"). That certificate holds for one cell and one density; code, relaxation and certificates here are our own.
- **Between certificates and open cells:** E0 at fixed electron numbers is concave in (U, t2) and does not decrease with U; negative U by the particle-hole map; ends of lines with the key FENT are entropy certificates of the section FENT, 1e-5 lowered (`lines.py`); an open cell inherits the floor of the torus with twice the open sides, because mirrored copies of its ground state with randomly turned spins are a trial state for it (as in section FENT).
- **Replay:** `cd fermions-wide && python3 replay.py && python3 lines.py && python3 tilted.py`, 13 minutes on one core, 1.5 GB; they write `floors.csv`, `lines.csv` and `tilted.csv`.
- **Kind of proof:** double precision with every rounding error bounded, not exact arithmetic. Values are rounded down.
- **Checks:** replayed from a clean copy; the tables of products of electron operators agree with Wick's theorem in random states (3.6e-15). A separate agent attacked the proof (`fermions-wide/breaker/REPORT.md`): it multiplied all nine operator identities out in exact integers with its own program, proved positivity again at the momenta of every cell, compared both sides of the identity on determinants and on an exact interacting ground state, and recomputed the rows. Verdict: sound. Where Z(k) is slightly negative at a momentum of a cell, its floor pays for that; for cells that are not listed here this has to be evaluated first.

| QMBL instance | Certified lower E/site | QMBL storage total lower | Key | Status |
|---|---:|---:|---|---|
| Hubbard/rectangular-4x16_64_O_28_8 | -0.862557 t | -55.203648 | FSOS-W `mid_U8_n0875`, open cell | ready |
| Hubbard/rectangular-6x16_96_P_42_8 | -0.862557 t | -82.805472 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/rectangular-6x32_192_P_84_8 | -0.862557 t | -165.610944 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.4 | -0.780596 t | -187.34304 | FSOS-W `mid_U12_tm05_n0875` + FENT `U12_tm03` | ready |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.5 | -0.803354 t | -192.80496 | FSOS-W `mid_U12_tm05_n0875` | ready |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.35 | -0.769216 t | -184.61184 | FSOS-W `mid_U12_tm05_n0875` + FENT `U12_tm03` | ready |
| Hubbard/rectangular-6x40_240_P_105_12_t12_-0.45 | -0.791975 t | -190.074 | FSOS-W `mid_U12_tm05_n0875` + FENT `U12_tm03` | ready |
| Hubbard/rectangular-6x48_288_P_120_8 | -0.937567 t | -270.019296 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/rectangular-6x48_288_P_126_8 | -0.862557 t | -248.416416 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.4 | -0.779626 t | -224.532288 | FSOS-W `mid_U12_tm05_n0875` + FENT `U12_tm03` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.5 | -0.801416 t | -230.807808 | FSOS-W `mid_U12_tm05_n0875` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.35 | -0.768732 t | -221.394816 | FSOS-W `mid_U12_tm05_n0875` + FENT `U12_tm03` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_-0.45 | -0.790521 t | -227.670048 | FSOS-W `mid_U12_tm05_n0875` + FENT `U12_tm03` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.1 | -0.749497 t | -215.855136 | FSOS-W `mid_U12_tp025_n0875` + FENT `U12` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.2 | -0.7712 t | -222.1056 | FSOS-W `mid_U12_tp025_n0875` + FENT `U12` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.05 | -0.738645 t | -212.72976 | FSOS-W `mid_U12_tp025_n0875` + FENT `U12` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.15 | -0.760349 t | -218.980512 | FSOS-W `mid_U12_tp025_n0875` + FENT `U12` | ready |
| Hubbard/rectangular-6x48_288_P_126_12_t12_0.25 | -0.782052 t | -225.230976 | FSOS-W `mid_U12_tp025_n0875` | ready |
| Hubbard/rectangular-6x48_288_P_132_8 | -0.787547 t | -226.813536 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/rectangular-6x64_384_P_168_8 | -0.862557 t | -331.221888 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/rectangular-8x10_80_P_35_8_t12_-0.2 | -0.852141 t | -68.17128 | FSOS-W `mid_U8_tm02_n0875` | ready |
| Hubbard/rectangular-8x12_96_P_42_8_t12_-0.2 | -0.852141 t | -81.805536 | FSOS-W `mid_U8_tm02_n0875` | ready |
| Hubbard/rectangular-8x16_128_O_56_8 | -0.862557 t | -110.407296 | FSOS-W `mid_U8_n0875`, open cell | ready |
| Hubbard/rectangular-8x16_128_O_60_8 | -0.750042 t | -96.005376 | FSOS-W `mid_U8_n0875`, open cell | ready |
| Hubbard/rectangular-8x16_128_P_56_8 | -0.862557 t | -110.407296 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/rectangular-8x16_128_P_56_8_t12_-0.2 | -0.852141 t | -109.074048 | FSOS-W `mid_U8_tm02_n0875` | ready |
| Hubbard/rectangular-8x18_144_P_63_8_t12_-0.2 | -0.853749 t | -122.939856 | FSOS-W `mid_U8_tm02_n0875` | ready |
| Hubbard/rectangular-8x20_160_P_70_8_t12_-0.2 | -0.852141 t | -136.34256 | FSOS-W `mid_U8_tm02_n0875` | ready |
| Hubbard/rectangular-8x24_192_P_84_8 | -0.862557 t | -165.610944 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/rectangular-8x24_192_P_84_8_t12_-0.2 | -0.852141 t | -163.611072 | FSOS-W `mid_U8_tm02_n0875` | ready |
| Hubbard/rectangular-8x32_256_P_112_8 | -0.862557 t | -220.814592 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/rectangular-8x32_256_P_112_8_t12_-0.2 | -0.852228 t | -218.170368 | FSOS-W `mid_U8_tm02_n0875` | ready |
| Hubbard/rectangular-8x48_384_P_176_8 | -0.787547 t | -302.418048 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/rectangular-10x16_160_O_70_8 | -0.862557 t | -138.00912 | FSOS-W `mid_U8_n0875`, open cell | ready |
| Hubbard/rectangular-10x16_160_P_70_8_t12_-0.2 | -0.852141 t | -136.34256 | FSOS-W `mid_U8_tm02_n0875` | ready |
| Hubbard/rectangular-12x16_192_O_84_8 | -0.862557 t | -165.610944 | FSOS-W `mid_U8_n0875`, open cell | ready |
| Hubbard/rectangular-12x16_192_P_84_8 | -0.862557 t | -165.610944 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/rectangular-12x16_192_P_84_8_t12_-0.2 | -0.852141 t | -163.611072 | FSOS-W `mid_U8_tm02_n0875` | ready |
| Hubbard/rectangular-14x16_224_P_98_8 | -0.862557 t | -193.212768 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/rectangular-16x32_512_P_224_8 | -0.862557 t | -441.629184 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/rectangular-16x32_512_P_224_8_t12_-0.2 | -0.852228 t | -436.340736 | FSOS-W `mid_U8_tm02_n0875` | ready |
| Hubbard/square_16_O_7_8 | -0.862557 t | -13.800912 | FSOS-W `mid_U8_n0875`, open cell | ready |
| Hubbard/square_36_O_16_8 | -0.837554 t | -30.151944 | FSOS-W `mid_U8_n0875`, open cell | ready |
| Hubbard/square_36_PA_18_6 | -0.727498 t | -26.189928 | FSOS-W `mid_U6_n1` | ready |
| Hubbard/square_50_P_21_8 | -0.925565 t | -46.27825 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/square_64_O_31_8 | -0.677997 t | -43.391808 | FSOS-W `mid_U8_n1`, open cell | ready |
| Hubbard/square_64_PA_32_6 | -0.727498 t | -46.559872 | FSOS-W `mid_U6_n1` | ready |
| Hubbard/square_64_PA_32_8 | -0.575783 t | -36.850112 | FSOS-W `mid_U8_n1` | ready |
| Hubbard/square_64_P_22_4 | -1.363411 t | -87.258304 | FSOS-W `mid_U4_n0875` | ready |
| Hubbard/square_64_P_25_4 | -1.261935 t | -80.76384 | FSOS-W `mid_U4_n0875` | ready |
| Hubbard/square_64_P_28_8_t12_-0.2 | -0.852141 t | -54.537024 | FSOS-W `mid_U8_tm02_n0875` | ready |
| Hubbard/square_100_PA_50_6 | -0.727498 t | -72.7498 | FSOS-W `mid_U6_n1` | ready |
| Hubbard/square_100_PA_50_8 | -0.575783 t | -57.5783 | FSOS-W `mid_U8_n1` | ready |
| Hubbard/square_144_PA_72_6 | -0.727498 t | -104.759712 | FSOS-W `mid_U6_n1` | ready |
| Hubbard/square_144_P_58_4 | -1.235626 t | -177.930144 | FSOS-W `mid_U4_n0875` | ready |
| Hubbard/square_144_P_60_2 | -1.402486 t | -201.957984 | FSOS-W `mid_U4_n0875` + `free` | ready |
| Hubbard/square_144_P_60_4 | -1.205559 t | -173.600496 | FSOS-W `mid_U4_n0875` | ready |
| Hubbard/square_144_P_60_6 | -1.071563 t | -154.305072 | FSOS-W `mid_U4_n0875` + `mid_U8_n0875` | ready |
| Hubbard/square_144_P_60_10 | -0.873128 t | -125.730432 | FSOS-W `mid_U10_n0875` | ready |
| Hubbard/square_144_P_63_-8 | -4.079604 t | -587.462976 | FSOS-W `mid_U8_n1`, particle-hole map | ready |
| Hubbard/square_144_P_63_8 | -0.862557 t | -124.208208 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/square_144_P_63_8_t12_-0.2 | -0.852141 t | -122.708304 | FSOS-W `mid_U8_tm02_n0875` | ready |
| Hubbard/square_196_PA_98_6 | -0.727498 t | -142.589608 | FSOS-W `mid_U6_n1` | ready |
| Hubbard/square_196_PA_98_8 | -0.575783 t | -112.853468 | FSOS-W `mid_U8_n1` | ready |
| Hubbard/square_196_P_98_6 | -0.727498 t | -142.589608 | FSOS-W `mid_U6_n1` | ready |
| Hubbard/square_196_P_98_8 | -0.575783 t | -112.853468 | FSOS-W `mid_U8_n1` | ready |
| Hubbard/square_256_O_112_8 | -0.862557 t | -220.814592 | FSOS-W `mid_U8_n0875`, open cell | ready |
| Hubbard/square_256_O_112_8_t12_-0.2 | -0.852228 t | -218.170368 | FSOS-W `mid_U8_tm02_n0875`, open cell | ready |
| Hubbard/square_256_PA_107_8 | -0.932879 t | -238.817024 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/square_256_PA_128_6 | -0.727498 t | -186.239488 | FSOS-W `mid_U6_n1` | ready |
| Hubbard/square_256_PA_128_8 | -0.575783 t | -147.400448 | FSOS-W `mid_U8_n1` | ready |
| Hubbard/square_256_P_106_8 | -0.946943 t | -242.417408 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/square_256_P_108_8 | -0.918815 t | -235.21664 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/square_256_P_109_8 | -0.90475 t | -231.616 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/square_256_P_110_8 | -0.890686 t | -228.015616 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/square_256_P_111_8 | -0.876622 t | -224.415232 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/square_256_P_112_-8 | -4.082792 t | -1045.194752 | FSOS-W `mid_U8_n1`, particle-hole map | ready |
| Hubbard/square_256_P_112_4 | -1.160459 t | -297.077504 | FSOS-W `mid_U4_n0875` | ready |
| Hubbard/square_256_P_112_6 | -1.011508 t | -258.946048 | FSOS-W `mid_U4_n0875` + `mid_U8_n0875` | ready |
| Hubbard/square_256_P_112_8 | -0.862557 t | -220.814592 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/square_256_P_112_8_t12_-0.1 | -0.857349 t | -219.481344 | FSOS-W `mid_U8_n0875` + `mid_U8_tm02_n0875` | ready |
| Hubbard/square_256_P_112_8_t12_-0.2 | -0.852141 t | -218.148096 | FSOS-W `mid_U8_tm02_n0875` | ready |
| Hubbard/square_256_P_112_8_t12_-0.3 | -0.859693 t | -220.081408 | FSOS-W `mid_U8_tm03_n0875` | ready |
| Hubbard/square_256_P_113_8 | -0.848493 t | -217.214208 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/square_256_P_114_6 | -0.988882 t | -253.153792 | FSOS-W `mid_U8_n0875` + FSOS `U4_n0875` | ready |
| Hubbard/square_256_P_114_8 | -0.834429 t | -213.613824 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/square_256_P_115_8 | -0.820364 t | -210.013184 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/square_256_P_116_8 | -0.8063 t | -206.4128 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/square_256_P_117_8 | -0.792235 t | -202.81216 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/square_256_P_118_8 | -0.778171 t | -199.211776 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/square_256_P_120_8 | -0.750042 t | -192.010752 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/square_256_P_128_-8 | -4.582792 t | -1173.194752 | FSOS-W `mid_U8_n1`, particle-hole map | ready |
| Hubbard/square_256_P_128_6 | -0.727498 t | -186.239488 | FSOS-W `mid_U6_n1` | ready |
| Hubbard/square_288_P_120_2 | -1.403176 t | -404.114688 | FSOS-W `mid_U4_n0875` + `free` | ready |
| Hubbard/square_288_P_120_4 | -1.205559 t | -347.200992 | FSOS-W `mid_U4_n0875` | ready |
| Hubbard/square_288_P_120_6 | -1.071563 t | -308.610144 | FSOS-W `mid_U4_n0875` + `mid_U8_n0875` | ready |
| Hubbard/square_400_P_175_8_t12_-0.2 | -0.852141 t | -340.8564 | FSOS-W `mid_U8_tm02_n0875` | ready |
| Hubbard/square_576_P_252_8_t12_-0.2 | -0.852141 t | -490.833216 | FSOS-W `mid_U8_tm02_n0875` | ready |
| Hubbard/square_1024_P_448_8 | -0.862557 t | -883.258368 | FSOS-W `mid_U8_n0875` | ready |
| Hubbard/square_1024_P_448_8_t12_-0.2 | -0.852228 t | -872.681472 | FSOS-W `mid_U8_tm02_n0875` | ready |

## PY-EXT333166 on the cubic pyrochlore cells — attributed floor carried over to 128, 432 and 1024 sites (added 2026-12-25 by Claude, thread "Improve Left to Solve physics bounds")

The outside floor of key PY-EXT333166 also holds on the three cubic cells. These rows replace the ENT `pyrochlore13` rows (-0.5429413) as the best floor there; those stay above as history and as our own proof. [Pinned check](https://github.com/jjoshua2/open-problems/tree/9f00104df09ed3b69f1017fb28b5c9575bf99175/research/pyrochlore-cubic-transfer), commit `9f00104df09ed3b69f1017fb28b5c9575bf99175`.

- **Not our bound:** the local inequalities are those of [Left to Solve PR #333166](https://github.com/lefttosolve2/open-math-agents/pull/333166) (nobody519, building on #300513, #296447, #294666, #287021, #220834; open there, not accepted). See the section PY-EXT333166 above for the replay of its exact lower half and for the proof that it carries over to finite cells.
- **What is new:** that proof needs a list of finite identities for every cell (crowns of 18 and stars of 16 different spins, equal multisets of ten-spin paths, even cover of the commutator terms, equal count of all bonds). They were checked for six cells with 48 to 256 sites; here for the cubic ones.
- **Replay:** `python3 cubic.py`, about a minute, integers only. It runs the unchanged function of the earlier audit on the cells modulo L(-1,1,1), L(1,-1,1), L(1,1,-1), and asserts that their bonds are those of the cubic torus.
- **Checks:** two of the six earlier cells as a control give the same counts as before. The external program was not run again for these rows.

| QMBL instance | Certified lower E/site | QMBL storage total lower | Key | Status |
|---|---:|---:|---|---|
| Heisenberg/pyrochlore-2x2x2_128_P | -5303575149/10000000000 = -0.5303575149 S·S | -5303575149/19531250 = -271.5430476288 (Pauli) | PY-EXT333166 | attributed; reproduced |
| Heisenberg/pyrochlore-3x3x3_432_P | -5303575149/10000000000 = -0.5303575149 S·S | -143196529023/156250000 = -916.4577857472 (Pauli) | PY-EXT333166 | attributed; reproduced |
| Heisenberg/pyrochlore-4x4x4_1024_P | -5303575149/10000000000 = -0.5303575149 S·S | -21214300596/9765625 = -2172.3443810304 (Pauli) | PY-EXT333166 | attributed; reproduced |


## Continuum hydrogen-chain proof and larger-basis transfers (2026-12-25 UTC)

[46 full-continuum geometry proofs, source metadata, independent integer replay, symbolic identities and exact transfer table](https://github.com/jjoshua2/open-problems/tree/f3c30f3c7bde883c7b901d8f86d7b8d50c389f63/research/certified-hchain-continuum-transfer). Positive shell/solid-ball Coulomb-square completion, nuclear short-range effective operator, full-continuum Barta supersolution with rational compact radial derivative, global finite geometry box cover. Exact fixed-point replay matches all 46 at six-decimal floor. All 168 benchmark IDs inherit the same 46 geometry floors, 46 bare continuum and 122 finite Gaussian subspace; one known exact comparator and one metadata-mismatched row excluded. The bound beats the elementary continuum united-atom Pauli floor, but is deliberately not claimed to be chemically accurate or better than known tight finite-basis values. H102 R1.8 −1.169328 Ha/atom continuum, H2 R15 −0.595647; H10 R1.8 −1.175278 across cc-pVDZ→cc-pV5Z. Existing stronger finite-basis records retained. No claim of exact state, thermodynamic limit or accepted record.

| QMBL instance | Certified physical lower E/atom | QMBL storage total lower E | Key | Status |
|---|---:|---:|---|---|
| Hchain/chain_102_O_R1.2_none | -59667/40000 Ha | -3043017/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_102_O_R1.8_none | -73083/62500 Ha | -3727233/31250 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_102_O_R1_none | -1639949/1000000 Ha | -83637399/500000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R1.2_ccpv5z | -1508579/1000000 Ha | -1508579/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R1.2_ccpvdz | -1508579/1000000 Ha | -1508579/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R1.2_ccpvqz | -1508579/1000000 Ha | -1508579/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R1.2_ccpvtz | -1508579/1000000 Ha | -1508579/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R1.2_none | -1508579/1000000 Ha | -1508579/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R1.4_ccpv5z | -1377043/1000000 Ha | -1377043/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R1.4_ccpvdz | -1377043/1000000 Ha | -1377043/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R1.4_ccpvqz | -1377043/1000000 Ha | -1377043/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R1.4_ccpvtz | -1377043/1000000 Ha | -1377043/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R1.4_none | -1377043/1000000 Ha | -1377043/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R1.6_ccpv5z | -1261117/1000000 Ha | -1261117/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R1.6_ccpvdz | -1261117/1000000 Ha | -1261117/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R1.6_ccpvqz | -1261117/1000000 Ha | -1261117/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R1.6_ccpvtz | -1261117/1000000 Ha | -1261117/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R1.6_none | -1261117/1000000 Ha | -1261117/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R1.8_ccpv5z | -587639/500000 Ha | -587639/50000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R1.8_ccpvdz | -587639/500000 Ha | -587639/50000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R1.8_ccpvqz | -587639/500000 Ha | -587639/50000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R1.8_ccpvtz | -587639/500000 Ha | -587639/50000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R1.8_none | -587639/500000 Ha | -587639/50000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R10_none | -127959/200000 Ha | -127959/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R15_none | -595647/1000000 Ha | -595647/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R1_augccpvqz | -166157/100000 Ha | -166157/10000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R1_augccpvtz | -166157/100000 Ha | -166157/10000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R1_ccpv5z | -166157/100000 Ha | -166157/10000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R1_ccpvdz | -166157/100000 Ha | -166157/10000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R1_ccpvqz | -166157/100000 Ha | -166157/10000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R1_ccpvtz | -166157/100000 Ha | -166157/10000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R1_none | -166157/100000 Ha | -166157/10000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R2.4_ccpv5z | -1072917/1000000 Ha | -1072917/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R2.4_ccpvdz | -1072917/1000000 Ha | -1072917/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R2.4_ccpvqz | -1072917/1000000 Ha | -1072917/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R2.4_ccpvtz | -1072917/1000000 Ha | -1072917/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R2.4_none | -1072917/1000000 Ha | -1072917/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R2.8_ccpv5z | -992899/1000000 Ha | -992899/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R2.8_ccpvdz | -992899/1000000 Ha | -992899/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R2.8_ccpvqz | -992899/1000000 Ha | -992899/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R2.8_ccpvtz | -992899/1000000 Ha | -992899/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R2.8_none | -992899/1000000 Ha | -992899/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R2_ccpv5z | -1154393/1000000 Ha | -1154393/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R2_ccpvdz | -1154393/1000000 Ha | -1154393/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R2_ccpvqz | -1154393/1000000 Ha | -1154393/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R2_ccpvtz | -1154393/1000000 Ha | -1154393/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R2_none | -1154393/1000000 Ha | -1154393/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R3.2_ccpv5z | -472563/500000 Ha | -472563/50000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R3.2_ccpvdz | -472563/500000 Ha | -472563/50000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R3.2_ccpvqz | -472563/500000 Ha | -472563/50000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R3.2_ccpvtz | -472563/500000 Ha | -472563/50000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R3.2_none | -472563/500000 Ha | -472563/50000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R3.6_ccpv5z | -114947/125000 Ha | -114947/12500 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R3.6_ccpvdz | -114947/125000 Ha | -114947/12500 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R3.6_ccpvqz | -114947/125000 Ha | -114947/12500 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R3.6_ccpvtz | -114947/125000 Ha | -114947/12500 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_10_O_R3.6_none | -114947/125000 Ha | -114947/12500 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_2_O_R1.4_none | -241291/200000 Ha | -241291/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_2_O_R10_none | -127959/200000 Ha | -127959/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_2_O_R15_none | -595647/1000000 Ha | -595647/500000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R1.2_ccpv5z | -299217/200000 Ha | -897651/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R1.2_ccpvdz | -299217/200000 Ha | -897651/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R1.2_ccpvqz | -299217/200000 Ha | -897651/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R1.2_ccpvtz | -299217/200000 Ha | -897651/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R1.2_none | -299217/200000 Ha | -897651/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R1.4_ccpv5z | -342847/250000 Ha | -1028541/25000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R1.4_ccpvdz | -342847/250000 Ha | -1028541/25000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R1.4_ccpvqz | -342847/250000 Ha | -1028541/25000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R1.4_ccpvtz | -342847/250000 Ha | -1028541/25000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R1.4_none | -342847/250000 Ha | -1028541/25000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R1.6_ccpv5z | -1256169/1000000 Ha | -3768507/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R1.6_ccpvdz | -1256169/1000000 Ha | -3768507/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R1.6_ccpvqz | -1256169/1000000 Ha | -3768507/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R1.6_ccpvtz | -1256169/1000000 Ha | -3768507/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R1.6_none | -1256169/1000000 Ha | -3768507/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R1.8_ccpv5z | -3659/3125 Ha | -21954/625 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R1.8_ccpvdz | -3659/3125 Ha | -21954/625 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R1.8_ccpvqz | -3659/3125 Ha | -21954/625 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R1.8_ccpvtz | -3659/3125 Ha | -21954/625 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R1.8_none | -3659/3125 Ha | -21954/625 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R1_ccpv5z | -1646577/1000000 Ha | -4939731/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R1_ccpvdz | -1646577/1000000 Ha | -4939731/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R1_ccpvqz | -1646577/1000000 Ha | -4939731/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R1_ccpvtz | -1646577/1000000 Ha | -4939731/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R1_none | -1646577/1000000 Ha | -4939731/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R2.4_ccpv5z | -534809/500000 Ha | -1604427/50000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R2.4_ccpvdz | -534809/500000 Ha | -1604427/50000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R2.4_ccpvqz | -534809/500000 Ha | -1604427/50000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R2.4_ccpvtz | -534809/500000 Ha | -1604427/50000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R2.4_none | -534809/500000 Ha | -1604427/50000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R2.8_ccpv5z | -992239/1000000 Ha | -2976717/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R2.8_ccpvdz | -992239/1000000 Ha | -2976717/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R2.8_ccpvqz | -992239/1000000 Ha | -2976717/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R2.8_ccpvtz | -992239/1000000 Ha | -2976717/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R2.8_none | -992239/1000000 Ha | -2976717/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R2_ccpv5z | -575217/500000 Ha | -1725651/50000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R2_ccpvdz | -575217/500000 Ha | -1725651/50000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R2_ccpvqz | -575217/500000 Ha | -1725651/50000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R2_ccpvtz | -575217/500000 Ha | -1725651/50000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R2_none | -575217/500000 Ha | -1725651/50000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R3.2_ccpv5z | -944549/1000000 Ha | -2833647/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R3.2_ccpvdz | -944549/1000000 Ha | -2833647/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R3.2_ccpvqz | -944549/1000000 Ha | -2833647/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R3.2_ccpvtz | -944549/1000000 Ha | -2833647/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R3.2_none | -944549/1000000 Ha | -2833647/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R3.6_ccpv5z | -919063/1000000 Ha | -2757189/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R3.6_ccpvdz | -919063/1000000 Ha | -2757189/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R3.6_ccpvqz | -919063/1000000 Ha | -2757189/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R3.6_ccpvtz | -919063/1000000 Ha | -2757189/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_30_O_R3.6_none | -919063/1000000 Ha | -2757189/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_4_O_R10_none | -127959/200000 Ha | -127959/50000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_4_O_R15_none | -595647/1000000 Ha | -595647/250000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R1.2_ccpv5z | -746793/500000 Ha | -746793/10000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R1.2_ccpvdz | -746793/500000 Ha | -746793/10000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R1.2_ccpvqz | -746793/500000 Ha | -746793/10000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R1.2_ccpvtz | -746793/500000 Ha | -746793/10000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R1.2_none | -746793/500000 Ha | -746793/10000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R1.4_ccpv5z | -1370257/1000000 Ha | -1370257/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R1.4_ccpvdz | -1370257/1000000 Ha | -1370257/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R1.4_ccpvqz | -1370257/1000000 Ha | -1370257/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R1.4_ccpvtz | -1370257/1000000 Ha | -1370257/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R1.4_none | -1370257/1000000 Ha | -1370257/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R1.6_ccpv5z | -1255179/1000000 Ha | -1255179/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R1.6_ccpvdz | -1255179/1000000 Ha | -1255179/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R1.6_ccpvqz | -1255179/1000000 Ha | -1255179/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R1.6_ccpvtz | -1255179/1000000 Ha | -1255179/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R1.6_none | -1255179/1000000 Ha | -1255179/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R1.8_ccpv5z | -1170001/1000000 Ha | -1170001/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R1.8_ccpvdz | -1170001/1000000 Ha | -1170001/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R1.8_ccpvqz | -1170001/1000000 Ha | -1170001/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R1.8_ccpvtz | -1170001/1000000 Ha | -1170001/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R1.8_none | -1170001/1000000 Ha | -1170001/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R1_ccpv5z | -1643409/1000000 Ha | -1643409/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R1_ccpvdz | -1643409/1000000 Ha | -1643409/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R1_ccpvqz | -1643409/1000000 Ha | -1643409/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R1_ccpvtz | -1643409/1000000 Ha | -1643409/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R1_none | -1643409/1000000 Ha | -1643409/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R2.4_ccpv5z | -534479/500000 Ha | -534479/10000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R2.4_ccpvdz | -534479/500000 Ha | -534479/10000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R2.4_ccpvqz | -534479/500000 Ha | -534479/10000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R2.4_ccpvtz | -534479/500000 Ha | -534479/10000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R2.4_none | -534479/500000 Ha | -534479/10000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R2.8_ccpv5z | -992107/1000000 Ha | -992107/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R2.8_ccpvdz | -992107/1000000 Ha | -992107/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R2.8_ccpvqz | -992107/1000000 Ha | -992107/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R2.8_ccpvtz | -992107/1000000 Ha | -992107/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R2.8_none | -992107/1000000 Ha | -992107/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R2_ccpv5z | -1149643/1000000 Ha | -1149643/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R2_ccpvdz | -1149643/1000000 Ha | -1149643/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R2_ccpvqz | -1149643/1000000 Ha | -1149643/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R2_ccpvtz | -1149643/1000000 Ha | -1149643/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R2_none | -1149643/1000000 Ha | -1149643/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R3.2_ccpv5z | -944433/1000000 Ha | -944433/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R3.2_ccpvdz | -944433/1000000 Ha | -944433/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R3.2_ccpvqz | -944433/1000000 Ha | -944433/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R3.2_ccpvtz | -944433/1000000 Ha | -944433/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R3.2_none | -944433/1000000 Ha | -944433/20000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R3.6_ccpv5z | -11487/12500 Ha | -11487/250 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R3.6_ccpvdz | -11487/12500 Ha | -11487/250 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R3.6_ccpvqz | -11487/12500 Ha | -11487/250 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R3.6_ccpvtz | -11487/12500 Ha | -11487/250 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_50_O_R3.6_none | -11487/12500 Ha | -11487/250 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_6_O_R10_none | -127959/200000 Ha | -383877/100000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_6_O_R15_none | -595647/1000000 Ha | -1786941/500000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_82_O_R1.2_none | -1492123/1000000 Ha | -61177043/500000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_82_O_R1_none | -1640761/1000000 Ha | -67271201/500000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_8_O_R10_none | -127959/200000 Ha | -127959/25000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |
| Hchain/chain_8_O_R15_none | -595647/1000000 Ha | -595647/125000 | HC-CONTINUUM-SMEAR | ready, continuum lower and subspace transfer |

### HC-GAUSSIAN-RANGE: finite hydrogen basis lower bounds

Proof, pinned sources, replay and diagnostic: [HC-GAUSSIAN-RANGE](https://github.com/jjoshua2/open-problems/tree/59cd2fa3de7b63a73b345c1ac3a11ef5cfa9f6cf/research/certified-hchain-gaussian-range); matched parameter certificates in [matched_batch.json](research/certified-hchain-gaussian-range/matched_batch.json). These apply to the finite Gaussian basis only, not the continuum.

| Instance | Certified lower/site | Certified lower total | Certificate | Status |
|---|---:|---:|---|---|
| Hchain/chain_10_O_R1.2_ccpvdz | -1289781/1000000 Ha | -1289781/100000 | HC-GAUSSIAN-RANGE | ready, independent interval arithmetic replay |
| Hchain/chain_10_O_R1.4_ccpvdz | -832637/1000000 Ha | -832637/100000 | HC-GAUSSIAN-RANGE | ready, independent interval arithmetic replay |
| Hchain/chain_10_O_R1.6_ccpvdz | -3931/5000 Ha | -3931/500 | HC-GAUSSIAN-RANGE | ready, independent interval arithmetic replay |
| Hchain/chain_10_O_R1.8_ccpvdz | -769957/1000000 Ha | -769957/100000 | HC-GAUSSIAN-RANGE | ready, independent interval arithmetic replay |
| Hchain/chain_10_O_R2.4_ccpvdz | -142433/200000 Ha | -142433/20000 | HC-GAUSSIAN-RANGE | ready, independent interval arithmetic replay |
| Hchain/chain_10_O_R2.8_ccpvdz | -338443/500000 Ha | -338443/50000 | HC-GAUSSIAN-RANGE | ready, independent interval arithmetic replay |
| Hchain/chain_10_O_R2_ccpvdz | -150023/200000 Ha | -150023/20000 | HC-GAUSSIAN-RANGE | ready, independent interval arithmetic replay |
| Hchain/chain_10_O_R3.2_ccpvdz | -645979/1000000 Ha | -645979/100000 | HC-GAUSSIAN-RANGE | ready, independent interval arithmetic replay |

## ZPF — zero-point motion of the electron crystal in the floors of the dilute 3D gas, 173 cells (added 2026-12-25 by Claude, thread "Prove lower bounds for our records")

79 of the 173 instances had no row before. Gaps to the best known energies: 5.0 to 24.3%, before 12 to 25% where there was a row. Energies in Ha per electron. [Pinned code, proof and certificates](https://github.com/jjoshua2/open-problems/tree/91f50ec17ea2315b3e6af7961b5e834ef0c06a39/research/proved-bounds/dilute-gas), commit `91f50ec17ea2315b3e6af7961b5e834ef0c06a39`. Older rows stay valid.

- **ZPF:** at low density the floors so far stayed close to the energy of resting point charges. Here a part of the kinetic energy is kept: for any smooth fields A_i of all positions, sum p_i^2 >= sum (div A_i - |A_i|^2). A_i is the electric field of the smeared electrons at electron i, averaged over its neighbourhood and made weaker where other electrons are close. Its divergence comes from the uniform background and gives a constant, up to half of the plasma frequency per electron; its square is paid by the energy of the field (a Schur test, for every configuration); all costs of close pairs are paid by the repulsion of the unsmeared charges at short distance.
- **Range:** E0/N >= [cl + eps (1 - 1/N) G]/rs + (1 - x) T_F/N with x = eps^2 rs <= 1 for every number of electrons, shape of the cell and spin polarisation; cl and G are two numbers of the certificate, T_F is the kinetic energy of the filled Fermi sea of the cell. One certificate per density; the key names it.
- **Limit of the method:** the field carries only the longitudinal waves of the crystal, at most 0.866/rs^1.5 of the zero-point energy 1.325/rs^1.5. At rs 15 and below the older floors are better.
- **Prior art:** the smeared charges go back to Onsager (1939) and to Lieb and Narnhofer (J. Stat. Phys. 12, 291, 1975), whose bound -0.9/rs is the classical part; the inequality for the kinetic energy is of the type of Barta (1937). We do not know of a published floor that contains zero-point motion, but searched only briefly.
- **Replay:** `cd dilute-gas && python3 check/replay.py`, 15 seconds.
- **Kind of proof:** a proof on paper plus one inequality in the distance r (in 2D a second one in the momentum q) per density, checked for all values by a program: double precision with a bound for rounding and tails, interval arithmetic for the constants. Not exact arithmetic. Values are rounded down.
- **Checks:** replayed from a clean copy. The bound stayed below the local energy on crystals, random, paired and clustered positions, also after minimising over the positions, and below plane-wave energies of two electrons. A separate agent attacked the proof (`dilute-gas/breaker/REPORT.md`): it derived the theorem again, computed every floor from the decimal numbers of the certificates alone with its own program, proved the inequality again for all distances with its own error bounds, checked the convention of the energy against the code of the benchmark, and saw the inequality fail when a number was spoilt on purpose. Verdict: sound.

| QMBL instance | Certified lower E per electron | QMBL storage total lower | Key | Status |
|---|---:|---:|---|---|
| HEG3D/bcc_27_P_27_0_30 | -0.02645213 Ha | -0.71420751 | ZPF `rs70` | ready |
| HEG3D/bcc_27_P_27_0_50 | -0.01637542 Ha | -0.44213634 | ZPF `rs70` | ready |
| HEG3D/bcc_27_P_27_0_70 | -0.01185106 Ha | -0.31997862 | ZPF `rs70` | ready |
| HEG3D/bcc_27_P_27_0_90 | -0.00929056 Ha | -0.25084512 | ZPF `rs90` | ready |
| HEG3D/bcc_64_P_32_32_80 | -0.01039425 Ha | -0.665232 | ZPF `rs80` | ready |
| HEG3D/bcc_64_P_32_32_90 | -0.00927385 Ha | -0.5935264 | ZPF `rs90` | ready |
| HEG3D/bcc_64_P_32_32_100 | -0.00837347 Ha | -0.53590208 | ZPF `rs100` | ready |
| HEG3D/bcc_64_P_32_32_125 | -0.00674201 Ha | -0.43148864 | ZPF `rs125` | ready |
| HEG3D/bcc_64_P_64_0_80 | -0.01039425 Ha | -0.665232 | ZPF `rs80` | ready |
| HEG3D/bcc_64_P_64_0_90 | -0.00927385 Ha | -0.5935264 | ZPF `rs90` | ready |
| HEG3D/bcc_64_P_64_0_100 | -0.00837347 Ha | -0.53590208 | ZPF `rs100` | ready |
| HEG3D/bcc_64_P_64_0_125 | -0.00674201 Ha | -0.43148864 | ZPF `rs125` | ready |
| HEG3D/bcc_216_P_108_108_80 | -0.01038411 Ha | -2.24296776 | ZPF `rs80` | ready |
| HEG3D/bcc_216_P_108_108_90 | -0.00926527 Ha | -2.00129832 | ZPF `rs90` | ready |
| HEG3D/bcc_216_P_108_108_100 | -0.00836609 Ha | -1.80707544 | ZPF `rs100` | ready |
| HEG3D/bcc_216_P_108_108_125 | -0.00673664 Ha | -1.45511424 | ZPF `rs125` | ready |
| HEG3D/bcc_216_P_216_0_80 | -0.01038411 Ha | -2.24296776 | ZPF `rs80` | ready |
| HEG3D/bcc_216_P_216_0_90 | -0.00926527 Ha | -2.00129832 | ZPF `rs90` | ready |
| HEG3D/bcc_216_P_216_0_100 | -0.00836609 Ha | -1.80707544 | ZPF `rs100` | ready |
| HEG3D/bcc_216_P_216_0_125 | -0.00673664 Ha | -1.45511424 | ZPF `rs125` | ready |
| HEG3D/bcc_512_P_256_256_80 | -0.01038164 Ha | -5.31539968 | ZPF `rs80` | ready |
| HEG3D/bcc_512_P_256_256_90 | -0.00926319 Ha | -4.74275328 | ZPF `rs90` | ready |
| HEG3D/bcc_512_P_256_256_100 | -0.00836429 Ha | -4.28251648 | ZPF `rs100` | ready |
| HEG3D/bcc_512_P_256_256_125 | -0.00673533 Ha | -3.44848896 | ZPF `rs125` | ready |
| HEG3D/bcc_512_P_512_0_80 | -0.01038164 Ha | -5.31539968 | ZPF `rs80` | ready |
| HEG3D/bcc_512_P_512_0_90 | -0.00926319 Ha | -4.74275328 | ZPF `rs90` | ready |
| HEG3D/bcc_512_P_512_0_100 | -0.00836429 Ha | -4.28251648 | ZPF `rs100` | ready |
| HEG3D/bcc_512_P_512_0_125 | -0.00673533 Ha | -3.44848896 | ZPF `rs125` | ready |
| HEG3D/fcc_130_P_65_65_30 | -0.02671769 Ha | -3.4732997 | ZPF `rs30` | ready |
| HEG3D/fcc_130_P_65_65_40 | -0.02026624 Ha | -2.6346112 | ZPF `rs40` | ready |
| HEG3D/fcc_130_P_65_65_50 | -0.01635015 Ha | -2.1255195 | ZPF `rs50` | ready |
| HEG3D/fcc_130_P_65_65_60 | -0.01371506 Ha | -1.7829578 | ZPF `rs60` | ready |
| HEG3D/fcc_130_P_65_65_70 | -0.01181834 Ha | -1.5363842 | ZPF `rs70` | ready |
| HEG3D/fcc_130_P_65_65_80 | -0.01038694 Ha | -1.3503022 | ZPF `rs80` | ready |
| HEG3D/fcc_130_P_65_65_100 | -0.00836815 Ha | -1.0878595 | ZPF `rs100` | ready |
| HEG3D/fcc_136_P_85_51_30 | -0.02669737 Ha | -3.63084232 | ZPF `rs40` | ready |
| HEG3D/fcc_136_P_85_51_40 | -0.02026541 Ha | -2.75609576 | ZPF `rs40` | ready |
| HEG3D/fcc_136_P_85_51_50 | -0.01634955 Ha | -2.2235388 | ZPF `rs50` | ready |
| HEG3D/fcc_136_P_85_51_60 | -0.01371459 Ha | -1.86518424 | ZPF `rs60` | ready |
| HEG3D/fcc_136_P_85_51_70 | -0.01181796 Ha | -1.60724256 | ZPF `rs70` | ready |
| HEG3D/fcc_136_P_85_51_80 | -0.01038662 Ha | -1.41258032 | ZPF `rs80` | ready |
| HEG3D/fcc_137_P_137_0_30 | -0.0264575 Ha | -3.6246775 | ZPF `rs60` | ready |
| HEG3D/fcc_137_P_137_0_40 | -0.02020744 Ha | -2.76841928 | ZPF `rs60` | ready |
| HEG3D/fcc_137_P_137_0_50 | -0.01634083 Ha | -2.23869371 | ZPF `rs60` | ready |
| HEG3D/fcc_137_P_137_0_60 | -0.01371451 Ha | -1.87888787 | ZPF `rs60` | ready |
| HEG3D/fcc_137_P_137_0_70 | -0.0118179 Ha | -1.6190523 | ZPF `rs70` | ready |
| HEG3D/fcc_137_P_137_0_80 | -0.01038657 Ha | -1.42296009 | ZPF `rs80` | ready |
| HEG3D/fcc_137_P_137_0_100 | -0.00836788 Ha | -1.14639956 | ZPF `rs100` | ready |
| HEG3D/fcc_140_P_105_35_30 | -0.02666312 Ha | -3.7328368 | ZPF `rs40` | ready |
| HEG3D/fcc_140_P_105_35_40 | -0.02026489 Ha | -2.8370846 | ZPF `rs40` | ready |
| HEG3D/fcc_140_P_105_35_50 | -0.01634917 Ha | -2.2888838 | ZPF `rs50` | ready |
| HEG3D/fcc_140_P_105_35_60 | -0.0137143 Ha | -1.920002 | ZPF `rs60` | ready |
| HEG3D/fcc_140_P_105_35_70 | -0.01181773 Ha | -1.6544822 | ZPF `rs70` | ready |
| HEG3D/fcc_140_P_105_35_80 | -0.01038643 Ha | -1.4541002 | ZPF `rs80` | ready |
| HEG3D/fcc_140_P_105_35_100 | -0.00836778 Ha | -1.1714892 | ZPF `rs100` | ready |
| HEG3D/fcc_152_P_133_19_30 | -0.02659824 Ha | -4.04293248 | ZPF `rs50` | ready |
| HEG3D/fcc_152_P_133_19_40 | -0.02025275 Ha | -3.078418 | ZPF `rs50` | ready |
| HEG3D/fcc_152_P_133_19_50 | -0.01634816 Ha | -2.48492032 | ZPF `rs50` | ready |
| HEG3D/fcc_152_P_133_19_60 | -0.01371352 Ha | -2.08445504 | ZPF `rs60` | ready |
| HEG3D/fcc_152_P_133_19_70 | -0.0118171 Ha | -1.7961992 | ZPF `rs70` | ready |
| HEG3D/fcc_152_P_133_19_80 | -0.01038591 Ha | -1.57865832 | ZPF `rs80` | ready |
| HEG3D/fcc_169_P_169_0_30 | -0.02646036 Ha | -4.47180084 | ZPF `rs60` | ready |
| HEG3D/fcc_169_P_169_0_40 | -0.02020708 Ha | -3.41499652 | ZPF `rs60` | ready |
| HEG3D/fcc_169_P_169_0_50 | -0.01633933 Ha | -2.76134677 | ZPF `rs60` | ready |
| HEG3D/fcc_169_P_169_0_60 | -0.0137126 Ha | -2.3174294 | ZPF `rs60` | ready |
| HEG3D/fcc_169_P_169_0_70 | -0.01181636 Ha | -1.99696484 | ZPF `rs70` | ready |
| HEG3D/fcc_169_P_169_0_80 | -0.0103853 Ha | -1.7551157 | ZPF `rs80` | ready |
| HEG3D/fcc_178_P_89_89_30 | -0.02670089 Ha | -4.75275842 | ZPF `rs40` | ready |
| HEG3D/fcc_178_P_89_89_40 | -0.02026117 Ha | -3.60648826 | ZPF `rs40` | ready |
| HEG3D/fcc_178_P_89_89_50 | -0.01634644 Ha | -2.90966632 | ZPF `rs50` | ready |
| HEG3D/fcc_178_P_89_89_60 | -0.01371218 Ha | -2.44076804 | ZPF `rs60` | ready |
| HEG3D/fcc_178_P_89_89_70 | -0.01181603 Ha | -2.10325334 | ZPF `rs70` | ready |
| HEG3D/fcc_178_P_89_89_80 | -0.01038502 Ha | -1.84853356 | ZPF `rs80` | ready |
| HEG3D/fcc_178_P_89_89_100 | -0.00836675 Ha | -1.4892815 | ZPF `rs100` | ready |
| HEG3D/fcc_181_P_181_0_30 | -0.02645247 Ha | -4.78789707 | ZPF `rs60` | ready |
| HEG3D/fcc_181_P_181_0_40 | -0.02020371 Ha | -3.65687151 | ZPF `rs60` | ready |
| HEG3D/fcc_181_P_181_0_50 | -0.01633787 Ha | -2.95715447 | ZPF `rs60` | ready |
| HEG3D/fcc_181_P_181_0_60 | -0.01371205 Ha | -2.48188105 | ZPF `rs60` | ready |
| HEG3D/fcc_181_P_181_0_70 | -0.01181593 Ha | -2.13868333 | ZPF `rs70` | ready |
| HEG3D/fcc_181_P_181_0_80 | -0.01038494 Ha | -1.87967414 | ZPF `rs80` | ready |
| HEG3D/fcc_181_P_181_0_100 | -0.00836669 Ha | -1.51437089 | ZPF `rs100` | ready |
| HEG3D/fcc_184_P_115_69_30 | -0.02669635 Ha | -4.9121284 | ZPF `rs40` | ready |
| HEG3D/fcc_184_P_115_69_40 | -0.02026073 Ha | -3.72797432 | ZPF `rs40` | ready |
| HEG3D/fcc_184_P_115_69_50 | -0.01634611 Ha | -3.00768424 | ZPF `rs50` | ready |
| HEG3D/fcc_184_P_115_69_60 | -0.01371193 Ha | -2.52299512 | ZPF `rs60` | ready |
| HEG3D/fcc_184_P_115_69_70 | -0.01181583 Ha | -2.17411272 | ZPF `rs70` | ready |
| HEG3D/fcc_184_P_115_69_80 | -0.01038485 Ha | -1.9108124 | ZPF `rs80` | ready |
| HEG3D/fcc_184_P_161_23_30 | -0.02659706 Ha | -4.89385904 | ZPF `rs50` | ready |
| HEG3D/fcc_184_P_161_23_40 | -0.02025082 Ha | -3.72615088 | ZPF `rs50` | ready |
| HEG3D/fcc_184_P_161_23_50 | -0.01634611 Ha | -3.00768424 | ZPF `rs50` | ready |
| HEG3D/fcc_184_P_161_23_60 | -0.01371193 Ha | -2.52299512 | ZPF `rs60` | ready |
| HEG3D/fcc_184_P_161_23_70 | -0.01181583 Ha | -2.17411272 | ZPF `rs70` | ready |
| HEG3D/fcc_184_P_161_23_80 | -0.01038485 Ha | -1.9108124 | ZPF `rs80` | ready |
| HEG3D/fcc_188_P_141_47_30 | -0.02666319 Ha | -5.01267972 | ZPF `rs40` | ready |
| HEG3D/fcc_188_P_141_47_40 | -0.02026044 Ha | -3.80896272 | ZPF `rs40` | ready |
| HEG3D/fcc_188_P_141_47_50 | -0.0163459 Ha | -3.0730292 | ZPF `rs50` | ready |
| HEG3D/fcc_188_P_141_47_60 | -0.01371177 Ha | -2.57781276 | ZPF `rs60` | ready |
| HEG3D/fcc_188_P_141_47_70 | -0.0118157 Ha | -2.2213516 | ZPF `rs70` | ready |
| HEG3D/fcc_188_P_141_47_80 | -0.01038475 Ha | -1.952333 | ZPF `rs80` | ready |
| HEG3D/fcc_188_P_141_47_100 | -0.00836655 Ha | -1.5729114 | ZPF `rs100` | ready |
| HEG3D/fcc_216_P_189_27_30 | -0.02658911 Ha | -5.74324776 | ZPF `rs50` | ready |
| HEG3D/fcc_216_P_189_27_40 | -0.02024746 Ha | -4.37345136 | ZPF `rs50` | ready |
| HEG3D/fcc_216_P_189_27_50 | -0.01634467 Ha | -3.53044872 | ZPF `rs50` | ready |
| HEG3D/fcc_216_P_189_27_60 | -0.01371081 Ha | -2.96153496 | ZPF `rs60` | ready |
| HEG3D/fcc_216_P_189_27_70 | -0.01181493 Ha | -2.55202488 | ZPF `rs70` | ready |
| HEG3D/fcc_216_P_189_27_80 | -0.01038411 Ha | -2.24296776 | ZPF `rs80` | ready |
| HEG3D/fcc_226_P_113_113_30 | -0.02670421 Ha | -6.03515146 | ZPF `rs40` | ready |
| HEG3D/fcc_226_P_113_113_40 | -0.02025826 Ha | -4.57836676 | ZPF `rs40` | ready |
| HEG3D/fcc_226_P_113_113_50 | -0.0163443 Ha | -3.6938118 | ZPF `rs50` | ready |
| HEG3D/fcc_226_P_113_113_60 | -0.01371053 Ha | -3.09857978 | ZPF `rs60` | ready |
| HEG3D/fcc_226_P_113_113_70 | -0.0118147 Ha | -2.6701222 | ZPF `rs70` | ready |
| HEG3D/fcc_226_P_113_113_80 | -0.01038392 Ha | -2.34676592 | ZPF `rs80` | ready |
| HEG3D/fcc_226_P_113_113_100 | -0.00836595 Ha | -1.8907047 | ZPF `rs100` | ready |
| HEG3D/fcc_229_P_229_0_30 | -0.02643613 Ha | -6.05387377 | ZPF `rs60` | ready |
| HEG3D/fcc_229_P_229_0_40 | -0.02019638 Ha | -4.62497102 | ZPF `rs60` | ready |
| HEG3D/fcc_229_P_229_0_50 | -0.01633436 Ha | -3.74056844 | ZPF `rs60` | ready |
| HEG3D/fcc_229_P_229_0_60 | -0.01371045 Ha | -3.13969305 | ZPF `rs60` | ready |
| HEG3D/fcc_229_P_229_0_70 | -0.01181463 Ha | -2.70555027 | ZPF `rs70` | ready |
| HEG3D/fcc_229_P_229_0_80 | -0.01038387 Ha | -2.37790623 | ZPF `rs80` | ready |
| HEG3D/fcc_229_P_229_0_100 | -0.00836591 Ha | -1.91579339 | ZPF `rs100` | ready |
| HEG3D/fcc_232_P_145_87_30 | -0.02669076 Ha | -6.19225632 | ZPF `rs40` | ready |
| HEG3D/fcc_232_P_145_87_40 | -0.02025798 Ha | -4.69985136 | ZPF `rs40` | ready |
| HEG3D/fcc_232_P_145_87_50 | -0.01634409 Ha | -3.79182888 | ZPF `rs50` | ready |
| HEG3D/fcc_232_P_145_87_60 | -0.01371037 Ha | -3.18080584 | ZPF `rs60` | ready |
| HEG3D/fcc_232_P_145_87_70 | -0.01181457 Ha | -2.74098024 | ZPF `rs70` | ready |
| HEG3D/fcc_232_P_145_87_80 | -0.01038382 Ha | -2.40904624 | ZPF `rs80` | ready |
| HEG3D/fcc_244_P_183_61_30 | -0.02666136 Ha | -6.50537184 | ZPF `rs40` | ready |
| HEG3D/fcc_244_P_183_61_40 | -0.02025746 Ha | -4.94282024 | ZPF `rs40` | ready |
| HEG3D/fcc_244_P_183_61_50 | -0.01634371 Ha | -3.98786524 | ZPF `rs50` | ready |
| HEG3D/fcc_244_P_183_61_60 | -0.01371008 Ha | -3.34525952 | ZPF `rs60` | ready |
| HEG3D/fcc_244_P_183_61_70 | -0.01181434 Ha | -2.88269896 | ZPF `rs70` | ready |
| HEG3D/fcc_244_P_183_61_80 | -0.01038362 Ha | -2.53360328 | ZPF `rs80` | ready |
| HEG3D/fcc_244_P_183_61_100 | -0.00836573 Ha | -2.04123812 | ZPF `rs100` | ready |
| HEG3D/fcc_274_P_137_137_30 | -0.02670247 Ha | -7.31647678 | ZPF `rs40` | ready |
| HEG3D/fcc_274_P_137_137_40 | -0.02025637 Ha | -5.55024538 | ZPF `rs40` | ready |
| HEG3D/fcc_274_P_137_137_50 | -0.01634291 Ha | -4.47795734 | ZPF `rs50` | ready |
| HEG3D/fcc_274_P_137_137_60 | -0.01370946 Ha | -3.75639204 | ZPF `rs60` | ready |
| HEG3D/fcc_274_P_137_137_70 | -0.01181383 Ha | -3.23698942 | ZPF `rs70` | ready |
| HEG3D/fcc_274_P_137_137_80 | -0.01038321 Ha | -2.84499954 | ZPF `rs80` | ready |
| HEG3D/rect-3x3x2_36_P_18_18_30 | -0.02679068 Ha | -0.96446448 | ZPF `rs30` | ready |
| HEG3D/rect-3x3x2_36_P_18_18_50 | -0.01638614 Ha | -0.58990104 | ZPF `rs50` | ready |
| HEG3D/rect-3x3x2_36_P_18_18_80 | -0.01040546 Ha | -0.37459656 | ZPF `rs80` | ready |
| HEG3D/rect-3x3x2_36_P_18_18_86.6 | -0.00963639 Ha | -0.34691004 | ZPF `rs86.6` | ready |
| HEG3D/rect-3x3x2_36_P_18_18_86.7 | -0.00963668 Ha | -0.34692048 | ZPF `rs90` | ready |
| HEG3D/rect-3x3x2_36_P_18_18_86.8 | -0.00962558 Ha | -0.34652088 | ZPF `rs90` | ready |
| HEG3D/rect-3x3x2_36_P_18_18_86.9 | -0.0096145 Ha | -0.346122 | ZPF `rs90` | ready |
| HEG3D/rect-3x3x2_36_P_18_18_87 | -0.00960345 Ha | -0.3457242 | ZPF `rs90` | ready |
| HEG3D/rect-3x3x2_36_P_18_18_87.1 | -0.00959242 Ha | -0.34532712 | ZPF `rs90` | ready |
| HEG3D/rect-3x3x2_36_P_18_18_100 | -0.00838163 Ha | -0.30173868 | ZPF `rs100` | ready |
| HEG3D/sc_7_P_7_0_50 | -0.0165516 Ha | -0.1158612 | ZPF `rs80` | ready |
| HEG3D/sc_7_P_7_0_100 | -0.00845888 Ha | -0.05921216 | ZPF `rs100` | ready |
| HEG3D/sc_14_P_7_7_30 | -0.02691772 Ha | -0.37684808 | ZPF `rs40` | ready |
| HEG3D/sc_14_P_7_7_40 | -0.02042182 Ha | -0.28590548 | ZPF `rs40` | ready |
| HEG3D/sc_14_P_7_7_50 | -0.01646436 Ha | -0.23050104 | ZPF `rs50` | ready |
| HEG3D/sc_14_P_7_7_60 | -0.01380341 Ha | -0.19324774 | ZPF `rs60` | ready |
| HEG3D/sc_14_P_7_7_70 | -0.01188941 Ha | -0.16645174 | ZPF `rs70` | ready |
| HEG3D/sc_14_P_7_7_80 | -0.01044571 Ha | -0.14623994 | ZPF `rs80` | ready |
| HEG3D/sc_14_P_7_7_90 | -0.00931739 Ha | -0.13044346 | ZPF `rs90` | ready |
| HEG3D/sc_14_P_7_7_100 | -0.00841093 Ha | -0.11775302 | ZPF `rs100` | ready |
| HEG3D/sc_19_P_19_0_50 | -0.01642052 Ha | -0.31198988 | ZPF `rs60` | ready |
| HEG3D/sc_19_P_19_0_100 | -0.00839831 Ha | -0.15956789 | ZPF `rs100` | ready |
| HEG3D/sc_27_P_27_0_50 | -0.01639434 Ha | -0.44264718 | ZPF `rs60` | ready |
| HEG3D/sc_27_P_27_0_70 | -0.01185106 Ha | -0.31997862 | ZPF `rs70` | ready |
| HEG3D/sc_27_P_27_0_90 | -0.00929056 Ha | -0.25084512 | ZPF `rs90` | ready |
| HEG3D/sc_54_P_27_27_20 | -0.03924936 Ha | -2.11946544 | ZPF `rs30` | ready |
| HEG3D/sc_54_P_27_27_50 | -0.01636955 Ha | -0.8839557 | ZPF `rs50` | ready |
| HEG3D/sc_54_P_27_27_100 | -0.00837541 Ha | -0.45227214 | ZPF `rs100` | ready |
| HEG3D/sc_66_P_33_33_20 | -0.03919462 Ha | -2.58684492 | ZPF `rs40` | ready |
| HEG3D/sc_114_P_57_57_20 | -0.0391348 Ha | -4.4613672 | ZPF `rs40` | ready |
| HEG3D/sc_128_P_64_64_110 | -0.00762897 Ha | -0.97650816 | ZPF `rs110` | ready |
| HEG3D/sc_128_P_64_64_200 | -0.00426321 Ha | -0.54569088 | ZPF `rs200` | ready |
| HEG3D/sc_162_P_81_81_20 | -0.03916885 Ha | -6.3453537 | ZPF `rs30` | ready |
| HEG3D/sc_246_P_123_123_20 | -0.03912259 Ha | -9.62415714 | ZPF `rs40` | ready |

## ZPF-2D — the same for the dilute 2D gas, 45 cells (added 2026-12-25 by Claude, thread "Prove lower bounds for our records")

Tightens 45 rows. Gaps to the best known energies: 4.7 to 17.5%, before 7 to 19%. Energies in Ha per electron. [Pinned code, proof and certificates](https://github.com/jjoshua2/open-problems/tree/91f50ec17ea2315b3e6af7961b5e834ef0c06a39/research/proved-bounds/dilute-gas) (section 1b of the report), commit `91f50ec17ea2315b3e6af7961b5e834ef0c06a39`. Older rows stay valid.

- **ZPF-2D:** as in section ZPF. In the plane the plasma frequency goes to zero for long waves, so the constant of the 3D bound is lost; it comes back through a second positive function T of the distance that is of positive type. The floor is [cl + (eps/2)(n T^(0) - T_per(0))]/rs + (1 - x) T_F/N, with T summed over the periods of the cell.
- **Replay:** `cd dilute-gas && python3 check/replay2d.py`, 25 seconds.
- **Kind of proof:** a proof on paper plus one inequality in the distance r (in 2D a second one in the momentum q) per density, checked for all values by a program: double precision with a bound for rounding and tails, interval arithmetic for the constants. Not exact arithmetic. Values are rounded down.
- **Checks:** replayed from a clean copy; the same tests as in 3D. A separate agent attacked the proof (`dilute-gas/breaker/REPORT.md`): it derived the theorem again, computed every floor from the decimal numbers of the certificates alone with its own program, proved the inequality again for all distances with its own error bounds, checked the convention of the energy against the code of the benchmark, and saw the inequality fail when a number was spoilt on purpose. Verdict: sound.

| QMBL instance | Certified lower E per electron | QMBL storage total lower | Key | Status |
|---|---:|---:|---|---|
| HEG2D/square_21_P_21_0_20 | -0.0510537 Ha | -1.0721277 | ZPF-2D `rs50` | ready |
| HEG2D/square_21_P_21_0_30 | -0.0345741 Ha | -0.7260561 | ZPF-2D `rs50` | ready |
| HEG2D/square_21_P_21_0_40 | -0.0261324 Ha | -0.5487804 | ZPF-2D `rs50` | ready |
| HEG2D/square_21_P_21_0_75 | -0.0141263 Ha | -0.2966523 | ZPF-2D `rs75` | ready |
| HEG2D/square_26_P_13_13_10 | -0.1001733 Ha | -2.6045058 | ZPF-2D `rs20` | ready |
| HEG2D/square_26_P_13_13_20 | -0.0513879 Ha | -1.3360854 | ZPF-2D `rs20` | ready |
| HEG2D/square_26_P_13_13_30 | -0.0346134 Ha | -0.8999484 | ZPF-2D `rs30` | ready |
| HEG2D/square_26_P_13_13_50 | -0.0210028 Ha | -0.5460728 | ZPF-2D `rs50` | ready |
| HEG2D/square_37_P_37_0_20 | -0.0510199 Ha | -1.8877363 | ZPF-2D `rs50` | ready |
| HEG2D/square_37_P_37_0_30 | -0.0345641 Ha | -1.2788717 | ZPF-2D `rs50` | ready |
| HEG2D/square_37_P_37_0_40 | -0.0261296 Ha | -0.9667952 | ZPF-2D `rs50` | ready |
| HEG2D/square_37_P_37_0_75 | -0.0141263 Ha | -0.5226731 | ZPF-2D `rs75` | ready |
| HEG2D/square_42_P_21_21_10 | -0.1003537 Ha | -4.2148554 | ZPF-2D `rs20` | ready |
| HEG2D/square_42_P_21_21_20 | -0.0513879 Ha | -2.1582918 | ZPF-2D `rs20` | ready |
| HEG2D/square_42_P_21_21_30 | -0.0346134 Ha | -1.4537628 | ZPF-2D `rs30` | ready |
| HEG2D/square_42_P_21_21_50 | -0.0210028 Ha | -0.8821176 | ZPF-2D `rs50` | ready |
| HEG2D/square_57_P_57_0_20 | -0.0509986 Ha | -2.9069202 | ZPF-2D `rs50` | ready |
| HEG2D/square_57_P_57_0_30 | -0.0345577 Ha | -1.9697889 | ZPF-2D `rs50` | ready |
| HEG2D/square_57_P_57_0_40 | -0.0261278 Ha | -1.4892846 | ZPF-2D `rs50` | ready |
| HEG2D/square_57_P_57_0_75 | -0.0141263 Ha | -0.8051991 | ZPF-2D `rs75` | ready |
| HEG2D/square_58_P_29_29_10 | -0.1002357 Ha | -5.8136706 | ZPF-2D `rs20` | ready |
| HEG2D/square_58_P_29_29_20 | -0.0513879 Ha | -2.9804982 | ZPF-2D `rs20` | ready |
| HEG2D/square_58_P_29_29_30 | -0.0346134 Ha | -2.0075772 | ZPF-2D `rs30` | ready |
| HEG2D/square_58_P_29_29_50 | -0.0210028 Ha | -1.2181624 | ZPF-2D `rs50` | ready |
| HEG2D/square_69_P_69_0_20 | -0.0510183 Ha | -3.5202627 | ZPF-2D `rs50` | ready |
| HEG2D/square_69_P_69_0_30 | -0.0345636 Ha | -2.3848884 | ZPF-2D `rs50` | ready |
| HEG2D/square_69_P_69_0_40 | -0.0261295 Ha | -1.8029355 | ZPF-2D `rs50` | ready |
| HEG2D/square_69_P_69_0_75 | -0.0141263 Ha | -0.9747147 | ZPF-2D `rs75` | ready |
| HEG2D/square_74_P_37_37_10 | -0.1002974 Ha | -7.4220076 | ZPF-2D `rs20` | ready |
| HEG2D/square_74_P_37_37_20 | -0.0513879 Ha | -3.8027046 | ZPF-2D `rs20` | ready |
| HEG2D/square_74_P_37_37_30 | -0.0346134 Ha | -2.5613916 | ZPF-2D `rs30` | ready |
| HEG2D/square_74_P_37_37_50 | -0.0210028 Ha | -1.5542072 | ZPF-2D `rs50` | ready |
| HEG2D/square_90_P_45_45_30 | -0.0346134 Ha | -3.115206 | ZPF-2D `rs30` | ready |
| HEG2D/square_113_P_113_0_20 | -0.0510042 Ha | -5.7634746 | ZPF-2D `rs50` | ready |
| HEG2D/square_113_P_113_0_30 | -0.0345594 Ha | -3.9052122 | ZPF-2D `rs50` | ready |
| HEG2D/square_113_P_113_0_40 | -0.0261283 Ha | -2.9524979 | ZPF-2D `rs50` | ready |
| HEG2D/square_113_P_113_0_75 | -0.0141263 Ha | -1.5962719 | ZPF-2D `rs75` | ready |
| HEG2D/square_114_P_57_57_10 | -0.1002618 Ha | -11.4298452 | ZPF-2D `rs20` | ready |
| HEG2D/square_114_P_57_57_20 | -0.0513879 Ha | -5.8582206 | ZPF-2D `rs20` | ready |
| HEG2D/square_114_P_57_57_30 | -0.0346134 Ha | -3.9459276 | ZPF-2D `rs30` | ready |
| HEG2D/square_114_P_57_57_50 | -0.0210028 Ha | -2.3943192 | ZPF-2D `rs50` | ready |
| HEG2D/triangular_16_P_16_0_30 | -0.0346175 Ha | -0.55388 | ZPF-2D `rs30` | ready |
| HEG2D/triangular_91_P_91_0_30 | -0.0346134 Ha | -3.1498194 | ZPF-2D `rs30` | ready |
| HEG2D/triangular_91_P_91_0_40 | -0.026179 Ha | -2.382289 | ZPF-2D `rs40` | ready |
| HEG2D/triangular_169_P_169_0_30 | -0.0346134 Ha | -5.8496646 | ZPF-2D `rs30` | ready |

## PQGT — conditions on two and three electrons for 16 hydrogen chains in STO-3G and STO-6G (added 2026-12-25 by Claude, thread "Prove lower bounds for our records")

1 of the 16 instances had no row before. Gaps to the best known energies: 0.2 to 0.7%, before 14 to 39% where there was a row (keys HC-STO6G-*, same Hamiltonian). Energies in Ha, nuclear repulsion included; per atom, and total for the storage column. [Pinned code, proof and certificates](https://github.com/jjoshua2/open-problems/tree/91f50ec17ea2315b3e6af7961b5e834ef0c06a39/research/proved-bounds/hydrogen-chains), commit `91f50ec17ea2315b3e6af7961b5e834ef0c06a39`.

- **PQGT:** the Hamiltonian of the chain in its basis set is written as a sum of squares of pair, hole and particle-hole operators and of operators on three nearby orbitals (whose products of six electron operators cancel), plus a two-electron rest. In a state of N electrons the rest is at least N (N - 1) / 2 times its least eigenvalue on pairs. No assumption on spin or on the symmetry of the ground state.
- **What is bounded:** the lowest energy of the basis set, not the energy of real hydrogen. The integrals are those of the benchmark (PySCF in double precision); the floors allow for a change of each integral by 1e-11.
- **Prior art:** the conditions are standard: Garrod and Percus (1964), Erdahl (1978), Zhao, Braams, Fukuda, Overton and Percus (2004); proved bounds of this kind for small molecules are due to Chaykin, Jansson, Keil, Lange, Ohlhus and Rump (J. Chem. Theory Comput. 16, 7342, 2020). Chains: Motta et al., Phys. Rev. X 7, 031059 (2017).
- **Replay:** `cd hydrogen-chains && python3 replay.py`, 30 seconds, 0.4 GB, needs PySCF for the integrals.
- **Kind of proof:** double precision with every rounding error bounded, not exact arithmetic. Values are rounded down.
- **Checks:** replayed from a clean copy. Both sides of the identity agree on explicit states for every certificate; floors of 4, 6 and 8 atoms lie below the exact energies of all spin sectors. A separate agent attacked the proof (`hydrogen-chains/breaker/REPORT.md`): its own expansion in spin orbitals reproduces all floors to 5e-9 from the stored matrices, the identity holds as an operator equation for 2 to 4 orbitals, and the integrals equal those of the code of the benchmark. It found that the 16-atom cell had been proved for the rounded distance in its name; the row here is for the exact distance of the instance. Verdict: sound.

| QMBL instance | Certified lower E per atom | QMBL storage total lower | Key | Status |
|---|---:|---:|---|---|
| Hchain/chain_16_O_R1.51178_sto3g | -0.5269329 Ha | -8.4309264 | PQGT | ready |
| Hchain/chain_20_O_R3.6_sto6g | -0.4830109 Ha | -9.660218 | PQGT | ready |
| Hchain/chain_22_O_R1.4_sto6g | -0.516269 Ha | -11.357918 | PQGT | ready |
| Hchain/chain_22_O_R1.8_sto6g | -0.5434135 Ha | -11.955097 | PQGT | ready |
| Hchain/chain_22_O_R1_sto6g | -0.3592364 Ha | -7.9032008 | PQGT | ready |
| Hchain/chain_22_O_R2.8_sto6g | -0.5081996 Ha | -11.1803912 | PQGT | ready |
| Hchain/chain_30_O_R1.2_sto6g | -0.4646531 Ha | -13.939593 | PQGT | ready |
| Hchain/chain_30_O_R1.4_sto6g | -0.516206 Ha | -15.48618 | PQGT | ready |
| Hchain/chain_30_O_R1.6_sto6g | -0.5379768 Ha | -16.139304 | PQGT | ready |
| Hchain/chain_30_O_R1.8_sto6g | -0.544195 Ha | -16.32585 | PQGT | ready |
| Hchain/chain_30_O_R1_sto6g | -0.3540005 Ha | -10.620015 | PQGT | ready |
| Hchain/chain_30_O_R2.4_sto6g | -0.5265841 Ha | -15.797523 | PQGT | ready |
| Hchain/chain_30_O_R2.8_sto6g | -0.509018 Ha | -15.27054 | PQGT | ready |
| Hchain/chain_30_O_R2_sto6g | -0.5422313 Ha | -16.266939 | PQGT | ready |
| Hchain/chain_30_O_R3.2_sto6g | -0.4943715 Ha | -14.831145 | PQGT | ready |
| Hchain/chain_30_O_R3.6_sto6g | -0.4836202 Ha | -14.508606 | PQGT | ready |

### HC-GAUSSIAN-CONTRACT: additional finite Gaussian hydrogen bounds

[Proof and matched results](https://github.com/jjoshua2/open-problems/tree/c1b1a47cc0246a97fd25bb7d6c9569c911b636aa/research/certified-hchain-gaussian-range). Contracted spherical relaxation is exact basis span. The dense H10 uses directed interval certificate plus independent numerical Gaussian-Hermite/Laplace diagnostic, because the conservative fast arithmetic failed. Other four have two interval certificates. These are not continuum upper bounds.

| Instance | Certified lower/site | Certified lower total | Certificate | Status |
|---|---:|---:|---|---|
| Hchain/chain_10_O_R1.8_ccpvdz | -153709/200000 Ha | -153709/20000 | HC-GAUSSIAN-CONTRACT | ready, independent interval replay |
| Hchain/chain_10_O_R1.8_ccpvtz | -781451/1000000 Ha | -781451/100000 | HC-GAUSSIAN-RANGE | ready, independent interval replay |
| Hchain/chain_10_O_R1_ccpvdz | -756873/1000000 Ha | -756873/100000 | HC-GAUSSIAN-CONTRACT | ready, directed interval with independent numerical diagnosis |
| Hchain/chain_10_O_R3.6_ccpvdz | -123769/200000 Ha | -123769/20000 | HC-GAUSSIAN-RANGE | ready, independent interval replay |
| Hchain/chain_30_O_R1.8_ccpvdz | -793137/1000000 Ha | -2379411/100000 | HC-GAUSSIAN-RANGE | ready, independent interval replay |

| Hchain/chain_10_O_R1.8_ccpvqz | -770377/1000000 Ha | -770377/100000 | HC-GAUSSIAN-CONTRACT | ready, directed intervals and independent numerical check ([replay](research/certified-hchain-gaussian-range/qz_registered.json)) |

### HC-GAUSSIAN-FIT: larger finite-basis systems and finer Gaussian reference search

[Proof and matched interval replays](https://github.com/jjoshua2/open-problems/tree/fd2c2205f8fb6331f500052a22b4f628a38520f3/research/certified-hchain-gaussian-range). Two independent interval evaluations. For the optimized H10, a single Gaussian reference wins; tested mixtures are not superior.

| Instance | Certified lower/site | Certified lower total | Certificate | Status |
|---|---:|---:|---|---|
| Hchain/chain_10_O_R1.8_ccpvdz | -2386/3125 Ha | -4772/625 | HC-GAUSSIAN-FIT | ready, independent interval replay |
| Hchain/chain_30_O_R2.8_ccpvdz | -67953/100000 Ha | -203859/10000 | HC-GAUSSIAN-FIT | ready, independent interval replay |
| Hchain/chain_50_O_R1.8_ccpvdz | -2487/3125 Ha | -4974/125 | HC-GAUSSIAN-FIT | ready, independent interval replay |

### HC-GAUSSIAN-ROWWISE: tighter spectral certification and five-zeta H10

[Proof and verification](https://github.com/jjoshua2/open-problems/tree/de8a077f641a51bc136a44ef9ed36888c347a99c/research/certified-hchain-gaussian-range). Individual congruence row errors and generalized min-max preserve all directions while reducing the roundoff penalty. Finite spherical Gaussian orbital basis only.

| Instance | Certified lower/site | Certified lower total | Certificate | Status |
|---|---:|---:|---|---|
| Hchain/chain_10_O_R1.8_ccpv5z | -770893/1000000 Ha | -770893/100000 | HC-GAUSSIAN-ROWWISE | ready, interval certificate independently checked |
| Hchain/chain_10_O_R1_ccpvdz | -751927/1000000 Ha | -751927/100000 | HC-GAUSSIAN-ROWWISE | ready, interval certificate independently checked |
| Hchain/chain_30_O_R1.8_ccpvtz | -774331/1000000 Ha | -2322993/100000 | HC-GAUSSIAN-ROWWISE | ready, interval certificate independently checked |
| Hchain/chain_50_O_R1.8_ccpvdz | -771877/1000000 Ha | -771877/20000 | HC-GAUSSIAN-ROWWISE | ready, interval certificate independently checked |

| Hchain/chain_30_O_R1.2_ccpvdz | -78491/100000 Ha | -235473/10000 | HC-GAUSSIAN-ROWWISE | ready, directed interval and independent numeric check ([dense30](research/certified-hchain-gaussian-range/dense30_registered.json)) |

### HC-RECT-CONTINUUM: H4 square and rectangular molecules

[Proof and independent norm-bound replay](https://github.com/jjoshua2/open-problems/tree/f913303c29b46eb644f9411ceaaac257bbd1c51e/research/certified-h4-continuum). Three-dimensional continuum electrons, fixed all-electron four-proton geometries. Seven new finite instances; all improve elementary united-atom Pauli floor, not a best-known claim. Geometry and source SHA pinned.

| Instance | Certified lower/electron | Certified lower total | Certificate | Status |
|---|---:|---:|---|---|
| Hsheet/square_4_O_R1_none | -2977829/1000000 Ha | -2977829/250000 | HC-RECT-CONTINUUM | ready, independent interval enclosure |
| Hsheet/square_4_O_R2.4_none | -1413673/1000000 Ha | -1413673/250000 | HC-RECT-CONTINUUM | ready, independent interval enclosure |
| Hsheet/square_4_O_R4_none | -887979/1000000 Ha | -887979/250000 | HC-RECT-CONTINUUM | ready, independent interval enclosure |
| Molecule/H4-g1cc6f1_q0_s0_none | -1371877/1000000 Ha | -1371877/250000 | HC-RECT-CONTINUUM | ready, independent interval enclosure |
| Molecule/H4-g4d1d07_q0_s0_none | -1249339/1000000 Ha | -1249339/250000 | HC-RECT-CONTINUUM | ready, independent interval enclosure |
| Molecule/H4-g83eb24_q0_s0_none | -1458269/1000000 Ha | -1458269/250000 | HC-RECT-CONTINUUM | ready, independent interval enclosure |
| Molecule/H4-gb0bf6c_q0_s0_none | -1574013/1000000 Ha | -1574013/250000 | HC-RECT-CONTINUUM | ready, independent interval enclosure |

### HC-GAUSSIAN-ROWWISE: six additional H30/H50 density transfers

[Proof and interval pairs](https://github.com/jjoshua2/open-problems/blob/f913303c29b46eb644f9411ceaaac257bbd1c51e/research/certified-hchain-gaussian-range/transfer_batch.json). Finite spherical Gaussian basis only.

| Instance | Certified lower/site | Certified lower total | Certificate | Status |
|---|---:|---:|---|---|
| Hchain/chain_30_O_R1.6_ccpvdz | -781779/1000000 Ha | -2345337/100000 | HC-GAUSSIAN-ROWWISE | ready, independent interval replay |
| Hchain/chain_30_O_R2.4_ccpvdz | -143071/200000 Ha | -429213/20000 | HC-GAUSSIAN-ROWWISE | ready, independent interval replay |
| Hchain/chain_30_O_R3.6_ccpvdz | -310847/500000 Ha | -932541/50000 | HC-GAUSSIAN-ROWWISE | ready, independent interval replay |
| Hchain/chain_50_O_R1.6_ccpvdz | -782683/1000000 Ha | -782683/20000 | HC-GAUSSIAN-ROWWISE | ready, independent interval replay |
| Hchain/chain_50_O_R2.4_ccpvdz | -35801/50000 Ha | -35801/1000 | HC-GAUSSIAN-ROWWISE | ready, independent interval replay |
| Hchain/chain_50_O_R3.6_ccpvdz | -62227/100000 Ha | -62227/2000 | HC-GAUSSIAN-ROWWISE | ready, independent interval replay |

### HC-RECT-POLY and HC-GAUSSIAN-WEIGHTED: optimized continuum supersolution and dense Gaussian spectra

[Proof code](https://github.com/jjoshua2/open-problems/commit/15e43e8cb31d59f6197fe396bbdf0ade1676aa23): exact rational polynomial range checks, independent gradient bounds, and weighted interval min-max. Polynomial results are continuum; Gaussian results finite basis. The exact registered parameter/results files are in the two research directories.

| Instance | Certified lower/electron | Certified lower total | Certificate | Status |
|---|---:|---:|---|---|
| Hsheet/square_4_O_R1_none | -1086343/500000 Ha | -1086343/125000 | HC-RECT-POLY | ready, interval proof independently checked |
| Hsheet/square_4_O_R2.4_none | -590621/500000 Ha | -590621/125000 | HC-RECT-POLY | ready, interval proof independently checked |
| Hchain/chain_30_O_R1_ccpvdz | -6029/8000 Ha | -18087/800 | HC-GAUSSIAN-WEIGHTED | ready, interval proof independently checked |
| Hchain/chain_30_O_R2.8_ccpvtz | -170419/250000 Ha | -511257/25000 | HC-GAUSSIAN-WEIGHTED | ready, interval proof independently checked |
| Hchain/chain_50_O_R1.8_ccpvtz | -788217/1000000 Ha | -788217/20000 | HC-GAUSSIAN-WEIGHTED | ready, interval proof independently checked |

### HC-RECT-PAIR: retaining every residual electron-pair repulsion

[Proof code and exact integer checker](research/certified-h4-continuum/PAIR_RETENTION.md). Dyadic position cover, all six pair terms, two independent integer minimizers and two gradient norm enclosures. R4 is a separate optimized radial proof.

| Instance | Certified lower/electron | Certified lower total | Certificate | Status |
|---|---:|---:|---|---|
| Hsheet/square_4_O_R1_none | -1948999/1000000 Ha | -1948999/250000 | HC-RECT-PAIR | ready, two independent enclosures |
| Hsheet/square_4_O_R4_none | -860787/1000000 Ha | -860787/250000 | HC-RECT-POLY | ready, two independent enclosures |

### HC-RECT-POLY-TRANSFER and HC-RECT-PAULI

[Proofs and matched replays](https://github.com/jjoshua2/open-problems/tree/596685e4e10bd01d406765085f26b292cd84df32/research/certified-h4-continuum). The square polynomial transfers without refit to all four rectangles; an independent weighted Neumann kinetic exclusion term tightens the dense square pair proof.

| Instance | Certified lower/electron | Certified lower total | Certificate | Status |
|---|---:|---:|---|---|
| Molecule/H4-g1cc6f1_q0_s0_none | -564441/500000 Ha | -564441/125000 | HC-RECT-POLY-TRANSFER | ready, independently checked interval proof |
| Molecule/H4-g4d1d07_q0_s0_none | -1088163/1000000 Ha | -1088163/250000 | HC-RECT-POLY-TRANSFER | ready, independently checked interval proof |
| Molecule/H4-g83eb24_q0_s0_none | -1248087/1000000 Ha | -1248087/250000 | HC-RECT-POLY-TRANSFER | ready, independently checked interval proof |
| Molecule/H4-gb0bf6c_q0_s0_none | -11363/8000 Ha | -11363/2000 | HC-RECT-POLY-TRANSFER | ready, independently checked interval proof |
| Hsheet/square_4_O_R1_none | -485279/250000 Ha | -485279/62500 | HC-RECT-PAULI | ready, independently checked interval proof |

### HC-RECT-PAULI: matched tighter local exclusion proof

[Pauli proof and matched integer search](research/certified-h4-continuum/PAULI_LOCALIZATION.md). Smaller interior cube improves the rigorous kinetic occupancy penalty; second row retains pair repulsion without Pauli.

| Instance | Certified lower/electron | Certified lower total | Certificate | Status |
|---|---:|---:|---|---|
| Hsheet/square_4_O_R1_none | -1932717/1000000 Ha | -1932717/250000 | HC-RECT-PAULI | ready, independent interval and integer replay |
| Hsheet/square_4_O_R2.4_none | -1178703/1000000 Ha | -1178703/250000 | HC-RECT-PAIR | ready, independent interval and integer replay |

### Interacting united-atom molecular continuum lower bounds (2026-12-25 UTC)

Exact convex transfer preserves spin-sector fermionic exclusion and full electron repulsion. [Proof, inputs, code and independent replay](https://github.com/jjoshua2/open-problems/tree/062eb319e6a77574bde680c197199c8fd28125a3/research/certified-molecule-united-atom). Physical values below are Ha/electron, storage totals are Ha including nuclear repulsion. The 213 new instances improve the elementary Pauli floor by 20.6–54.9% of the gap towards the listed numerical energy; they do not claim a global frontier.

| QMBL instance | Certified physical lower E/electron | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Molecule/AlH-R3.11389_q0_s0_none | -34117063254961/1400000000000 Ha/e | -34117063254961/100000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/B2-R3.00504_q0_s2_none | -8496885712657/607500000000 Ha/e | -8496885712657/60750000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BH-R2.3109_q0_s0_none | -660890191623581/97200000000000 Ha/e | -660890191623581/16200000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BH3-cccbdbexp_q0_s0_none | -197776061474093/20250000000000 Ha/e | -197776061474093/2531250000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/Be2-R4.64873_q0_s0_none | -83159017751327/8100000000000 Ha/e | -83159017751327/1012500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeH-R2.50748_q0_s1_none | -6590600248963/1250000000000 Ha/e | -6590600248963/250000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeH2-cccbdbexp_q0_s0_none | -641005070709251/97200000000000 Ha/e | -641005070709251/16200000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeO-R2.115_q0_s0_none | -219186980521477/12150000000000 Ha/e | -219186980521477/1012500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeO-R2.215_q0_s0_none | -1099392949771199/60750000000000 Ha/e | -1099392949771199/5062500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeO-R2.315_q0_s0_none | -1102552245560357/60750000000000 Ha/e | -1102552245560357/5062500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeO-R2.415_q0_s0_none | -1105449901946549/60750000000000 Ha/e | -1105449901946549/5062500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeO-R2.515_q0_s0_none | -221623425680299/12150000000000 Ha/e | -221623425680299/1012500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeO-R2.615_q0_s0_none | -222116072096257/12150000000000 Ha/e | -222116072096257/1012500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeO-R2.715_q0_s0_none | -222572427800173/12150000000000 Ha/e | -222572427800173/1012500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeO-R2.815_q0_s0_none | -1114981801817453/60750000000000 Ha/e | -1114981801817453/5062500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeO-R2.915_q0_s0_none | -1116956033223083/60750000000000 Ha/e | -1116956033223083/5062500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeO-R3.015_q0_s0_none | -223759860800929/12150000000000 Ha/e | -223759860800929/1012500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeO-R3.115_q0_s0_none | -1120524226742447/60750000000000 Ha/e | -1120524226742447/5062500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeO-R3.215_q0_s0_none | -1122141844799909/60750000000000 Ha/e | -1122141844799909/5062500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeO-R3.315_q0_s0_none | -1123661869007669/60750000000000 Ha/e | -1123661869007669/5062500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeO-R3.415_q0_s0_none | -1125092872764071/60750000000000 Ha/e | -1125092872764071/5062500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeO-R3.515_q0_s2_none | -1126442453831531/60750000000000 Ha/e | -1126442453831531/5062500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeO-R4.015_q0_s0_none | -226436390976949/12150000000000 Ha/e | -226436390976949/1012500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeO-R4.015_q0_s2_none | -226436390976949/12150000000000 Ha/e | -226436390976949/1012500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeO-R4.515_q0_s2_none | -1136650248617057/60750000000000 Ha/e | -1136650248617057/5062500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeO-R5.015_q0_s2_none | -1140227556560333/60750000000000 Ha/e | -1140227556560333/5062500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeO-R5.515_q0_s2_none | -1143156213924731/60750000000000 Ha/e | -1143156213924731/5062500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeO-R6.015_q0_s2_none | -1145597978959109/60750000000000 Ha/e | -1145597978959109/5062500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeO-R6.515_q0_s2_none | -1147664952737099/60750000000000 Ha/e | -1147664952737099/5062500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeO-R7.015_q0_s2_none | -1149437275941041/60750000000000 Ha/e | -1149437275941041/5062500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeO-R7.515_q0_s2_none | -230194752212131/12150000000000 Ha/e | -230194752212131/1012500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeO-R8.015_q0_s2_none | -230463708996013/12150000000000 Ha/e | -230463708996013/1012500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeO-R8.515_q0_s2_none | -1153505397728573/60750000000000 Ha/e | -1153505397728573/5062500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/BeO-R9.015_q0_s2_none | -1154560597371377/60750000000000 Ha/e | -1154560597371377/5062500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R1.88066_q0_s0_none | -53781147181021/3037500000000 Ha/e | -53781147181021/253125000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R1.88066_q0_s2_none | -53781147181021/3037500000000 Ha/e | -53781147181021/253125000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R2.11574_q0_s0_none | -4345561865000417/243000000000000 Ha/e | -4345561865000417/20250000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R2.11574_q0_s2_none | -4345561865000417/243000000000000 Ha/e | -4345561865000417/20250000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R2.11725_q0_s0_none | -4345807891937207/243000000000000 Ha/e | -4345807891937207/20250000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R2.11725_q0_s2_none | -4345807891937207/243000000000000 Ha/e | -4345807891937207/20250000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R2.23328_q0_s0_none | -218184831997801/12150000000000 Ha/e | -218184831997801/1012500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R2.23328_q0_s2_none | -218184831997801/12150000000000 Ha/e | -218184831997801/1012500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R2.23422_q0_s0_none | -4363834686961559/243000000000000 Ha/e | -4363834686961559/20250000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R2.23422_q0_s2_none | -4363834686961559/243000000000000 Ha/e | -4363834686961559/20250000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R2.34804_q0_s0_none | -4379651061897173/243000000000000 Ha/e | -4379651061897173/20250000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R2.34912_q0_s0_none | -136868544460801/7593750000000 Ha/e | -136868544460801/632812500000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R2.34912_q0_s2_none | -136868544460801/7593750000000 Ha/e | -136868544460801/632812500000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R2.35082_q0_s0_none | -1095004484353961/60750000000000 Ha/e | -1095004484353961/5062500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R2.35082_q0_s2_none | -1095004484353961/60750000000000 Ha/e | -1095004484353961/5062500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R2.46836_q0_s2_none | -219739241279689/12150000000000 Ha/e | -219739241279689/1012500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R2.46874_q0_s2_none | -17579320158323/972000000000 Ha/e | -17579320158323/81000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R2.5859_q0_s2_none | -881641853878447/48600000000000 Ha/e | -881641853878447/4050000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R2.58609_q0_s2_none | -881645973912343/48600000000000 Ha/e | -881645973912343/4050000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R2.82098_q0_s2_none | -221585102301931/12150000000000 Ha/e | -221585102301931/1012500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R2.82193_q0_s2_none | -4431788572705637/243000000000000 Ha/e | -4431788572705637/20250000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R3.05474_q0_s2_none | -2225738626231003/121500000000000 Ha/e | -2225738626231003/10125000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R3.05607_q0_s2_none | -4451580549355577/243000000000000 Ha/e | -4451580549355577/20250000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R3.29115_q0_s0_none | -223430963324173/12150000000000 Ha/e | -223430963324173/1012500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R3.29115_q0_s2_none | -223430963324173/12150000000000 Ha/e | -223430963324173/1012500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R3.29379_q0_s2_none | -4468797180798971/243000000000000 Ha/e | -4468797180798971/20250000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R3.52453_q0_s2_none | -2241643197219577/121500000000000 Ha/e | -2241643197219577/10125000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R3.52623_q0_s0_none | -1120846538665349/60750000000000 Ha/e | -1120846538665349/5062500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2-R3.52623_q0_s2_none | -1120846538665349/60750000000000 Ha/e | -1120846538665349/5062500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H4-g1e449c_q0_s0_none | -110870075341453/4000000000000 Ha/e | -110870075341453/250000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H4-g23ad13_q0_s0_none | -5543358242723/200000000000 Ha/e | -5543358242723/12500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H4-g3fefc6_q0_s0_augccpcv5z | -27700234618097/1000000000000 Ha/e | -27700234618097/62500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H4-g3fefc6_q0_s0_augccpcvqz | -27700234618097/1000000000000 Ha/e | -27700234618097/62500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H4-g3fefc6_q0_s0_none | -27700234618097/1000000000000 Ha/e | -27700234618097/62500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H4-g46673b_q0_s0_none | -110867869899183/4000000000000 Ha/e | -110867869899183/250000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H4-g8ec7c6_q0_s0_none | -221737505655647/8000000000000 Ha/e | -221737505655647/500000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H4-g9284b5_q0_s0_none | -110869620098083/4000000000000 Ha/e | -110869620098083/250000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H4-gb537ba_q0_s0_none | -44346885337561/1600000000000 Ha/e | -44346885337561/100000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H4-gc2381d_q0_s0_none | -110866970826391/4000000000000 Ha/e | -110866970826391/250000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H4-gf241c7_q0_s0_none | -44348148077221/1600000000000 Ha/e | -44348148077221/100000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H4-quest_q0_s0_none | -13847365188859/500000000000 Ha/e | -13847365188859/31250000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H4-w411_q0_s0_none | -221575157443963/8000000000000 Ha/e | -221575157443963/500000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H5-bh76c2h5_q0_s1_none | -60738386126179439/2065500000000000 Ha/e | -60738386126179439/121500000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H5-bh76c2h5ts_q0_s1_none | -24301446331878071/826200000000000 Ha/e | -24301446331878071/48600000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H6-bbmep00_q0_s0_none | -483850394324191/15187500000000 Ha/e | -483850394324191/843750000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H6-bbmep01_q0_s0_none | -15492028188222167/486000000000000 Ha/e | -15492028188222167/27000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H6-bbmep02_q0_s0_none | -15502604111248577/486000000000000 Ha/e | -15502604111248577/27000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H6-bbmep03_q0_s0_none | -970200214688117/30375000000000 Ha/e | -970200214688117/1687500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H6-bbmep04_q0_s0_none | -1941565336073059/60750000000000 Ha/e | -1941565336073059/3375000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H6-bbmep05_q0_s0_none | -15527648386509323/486000000000000 Ha/e | -15527648386509323/27000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H6-bbmep06_q0_s0_none | -3883269734733329/121500000000000 Ha/e | -3883269734733329/6750000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H6-bbmep07_q0_s0_none | -15531133146449513/486000000000000 Ha/e | -15531133146449513/27000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H6-bbmep08_q0_s0_none | -3107029391633431/97200000000000 Ha/e | -3107029391633431/5400000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H6-bbmep09_q0_s0_none | -15543395656023479/486000000000000 Ha/e | -15543395656023479/27000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H6-bbmep10_q0_s0_none | -388695583241459/12150000000000 Ha/e | -388695583241459/675000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H6-bbmep11_q0_s0_none | -15555165990392453/486000000000000 Ha/e | -15555165990392453/27000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H6-bbmep12_q0_s0_none | -15557240599859651/486000000000000 Ha/e | -15557240599859651/27000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H6-bbmep13_q0_s0_none | -7781196052075687/243000000000000 Ha/e | -7781196052075687/13500000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H6-bbmep14_q0_s0_none | -24904726635959/777600000000 Ha/e | -24904726635959/43200000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H6-bbmep15_q0_s0_none | -15568387588553999/486000000000000 Ha/e | -15568387588553999/27000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H6-bbmep16_q0_s0_none | -15571528931442947/486000000000000 Ha/e | -15571528931442947/27000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H6-bbmep17_q0_s0_none | -15574756437853907/486000000000000 Ha/e | -15574756437853907/27000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H6-bbmep18_q0_s0_none | -3115622335648573/97200000000000 Ha/e | -3115622335648573/5400000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/C2H6-bbmep19_q0_s0_none | -7790812661572171/243000000000000 Ha/e | -7790812661572171/13500000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/CH-R2.13713_q1_s0_none | -29242637627809/3000000000000 Ha/e | -29242637627809/500000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/CH2O-quest_q0_s0_none | -445249192519309/16000000000000 Ha/e | -445249192519309/1000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/CH4-g622e3f_q0_s0_augccpcv5z | -8185834407655237/607500000000000 Ha/e | -8185834407655237/60750000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/CH4-g622e3f_q0_s0_augccpcvqz | -8185834407655237/607500000000000 Ha/e | -8185834407655237/60750000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/CH4-g622e3f_q0_s0_none | -8185834407655237/607500000000000 Ha/e | -8185834407655237/60750000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/CH5N-bh76rkt18_q0_s2_none | -15723147785820539/486000000000000 Ha/e | -15723147785820539/27000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/CH5N-gbc120a_q0_s0_augccpcvqz | -15493266759571331/486000000000000 Ha/e | -15493266759571331/27000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/CH5N-gbc120a_q0_s0_none | -15493266759571331/486000000000000 Ha/e | -15493266759571331/27000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/CHF-quest_q0_s0_none | -17975482569653/640000000000 Ha/e | -17975482569653/40000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/CHN-bh76hcn_q0_s0_none | -321421291987879/14000000000000 Ha/e | -321421291987879/1000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/CHN-bh76hcnts_q0_s0_none | -160649551436223/7000000000000 Ha/e | -160649551436223/500000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/CHN-bh76hnc_q0_s0_none | -32114819017469/1400000000000 Ha/e | -32114819017469/100000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/CLiN-licn0_q0_s0_none | -56094739060999/2000000000000 Ha/e | -56094739060999/125000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/CLiN-licn1_q0_s0_none | -56140417798939/2000000000000 Ha/e | -56140417798939/125000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/CLiN-licn2_q0_s0_none | -449457863315141/16000000000000 Ha/e | -449457863315141/1000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/CLiN-licn3_q0_s0_none | -450049072363721/16000000000000 Ha/e | -450049072363721/1000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/CLiN-licn4_q0_s0_none | -112638919958357/4000000000000 Ha/e | -112638919958357/250000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/CO-R2.14209_q0_s0_none | -10091794624197/437500000000 Ha/e | -10091794624197/31250000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/CO-R2.173_q0_s0_augccpcv5z | -10101756140733/437500000000 Ha/e | -10101756140733/31250000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/CO-R2.173_q0_s0_augccpcvqz | -10101756140733/437500000000 Ha/e | -10101756140733/31250000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/CO-R2.173_q0_s0_none | -10101756140733/437500000000 Ha/e | -10101756140733/31250000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/ClH-R2.40864_q0_s0_none | -16435991918156189/486000000000000 Ha/e | -16435991918156189/27000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/F2-R2.66999_q0_s0_none | -1975931561129539/60750000000000 Ha/e | -1975931561129539/3375000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/FH-R1.73055_q0_s0_none | -34745386620546763/2430000000000000 Ha/e | -34745386620546763/243000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/FH-R1.7325_q0_s0_none | -34746807887242783/2430000000000000 Ha/e | -34746807887242783/243000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/FH2-bh76hfhts_q0_s1_none | -986466573040967/60750000000000 Ha/e | -10851132303450637/60750000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/H2O-cccbdbexp_q0_s0_none | -4222011022676687/303750000000000 Ha/e | -4222011022676687/30375000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/H2O-g1d3d4c_q0_s0_none | -16889617874511071/1215000000000000 Ha/e | -16889617874511071/121500000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/H2O-ge8915f_q0_s0_6311g | -675495293583731/48600000000000 Ha/e | -675495293583731/4860000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/H2O-ge8915f_q0_s0_none | -675495293583731/48600000000000 Ha/e | -675495293583731/4860000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/H2O-ge8915f_q0_s0_roosaugdzano | -675495293583731/48600000000000 Ha/e | -675495293583731/4860000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/H2O-quest_q0_s0_none | -16889617923480431/1215000000000000 Ha/e | -16889617923480431/121500000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/H2S-cccbdbexp_q0_s0_none | -3255360112796203/97200000000000 Ha/e | -3255360112796203/5400000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/H3N-cccbdbexp_q0_s0_none | -33104324409648037/2430000000000000 Ha/e | -33104324409648037/243000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/H3N-g4865db_q0_s0_augccpcv5z | -16558165277813393/1215000000000000 Ha/e | -16558165277813393/121500000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/H3N-g4865db_q0_s0_augccpcvqz | -16558165277813393/1215000000000000 Ha/e | -16558165277813393/121500000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/H3N-g4865db_q0_s0_none | -16558165277813393/1215000000000000 Ha/e | -16558165277813393/121500000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/H3N-gcfe3f5_q0_s0_none | -33103655437656157/2430000000000000 Ha/e | -33103655437656157/243000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/H3P-cccbdbexp_q0_s0_none | -4038336479806181/121500000000000 Ha/e | -4038336479806181/6750000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/H4Si-cccbdbexp_q0_s0_none | -1003150814516327/30375000000000 Ha/e | -1003150814516327/1687500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HHe-R1.4632_q1_s0_none | -208514776859/62500000000 Ha/e | -208514776859/31250000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HLi-R2.815_q0_s0_none | -1944910992429/500000000000 Ha/e | -1944910992429/125000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HLi-R2.882_q0_s0_none | -15584063510967/4000000000000 Ha/e | -15584063510967/1000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HLi-R2.948_q0_s0_none | -780368411133/200000000000 Ha/e | -780368411133/50000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HLi-R3.01392_q0_s0_none | -7814813627817/2000000000000 Ha/e | -7814813627817/500000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HLi-R3.01411_q0_s0_none | -15629689661907/4000000000000 Ha/e | -15629689661907/1000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HLi-R3.015_q0_s0_augccpcv5z | -781499121219/200000000000 Ha/e | -781499121219/50000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HLi-R3.015_q0_s0_augccpcvqz | -781499121219/200000000000 Ha/e | -781499121219/50000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HLi-R3.015_q0_s0_none | -781499121219/200000000000 Ha/e | -781499121219/50000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HLi-R3.082_q0_s0_none | -7825806699969/2000000000000 Ha/e | -7825806699969/500000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HLi-R3.148_q0_s0_none | -15672021277131/4000000000000 Ha/e | -15672021277131/1000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HLi-R3.215_q0_s0_none | -3922970331999/1000000000000 Ha/e | -3922970331999/250000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HLi-R3.281_q0_s0_none | -3142130384109/800000000000 Ha/e | -3142130384109/200000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HLi-R3.348_q0_s0_none | -3932237488083/1000000000000 Ha/e | -3932237488083/250000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HLi-R3.415_q0_s0_none | -15746529993999/4000000000000 Ha/e | -15746529993999/1000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HLi-R3.481_q0_s0_none | -492599562009/125000000000 Ha/e | -492599562009/31250000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HLi-R3.548_q0_s0_none | -7889730256539/2000000000000 Ha/e | -7889730256539/500000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HLi-R3.615_q0_s0_none | -1579513178133/400000000000 Ha/e | -1579513178133/100000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HLi-R3.682_q0_s0_none | -1976279090121/500000000000 Ha/e | -1976279090121/125000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HLi-R3.749_q0_s0_none | -3164958781953/800000000000 Ha/e | -3164958781953/200000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HLi-R3.816_q0_s0_none | -15838843777989/4000000000000 Ha/e | -15838843777989/1000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HLi-R3.883_q0_s0_none | -3963102198423/1000000000000 Ha/e | -3963102198423/250000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HLi-R3.95_q0_s0_none | -7932756814557/2000000000000 Ha/e | -7932756814557/500000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HLi-R4.017_q0_s0_none | -7939090655229/2000000000000 Ha/e | -7939090655229/500000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HLi-R4.084_q0_s0_none | -1589043335289/400000000000 Ha/e | -1589043335289/100000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HLi-R4.151_q0_s0_none | -15902289882513/4000000000000 Ha/e | -15902289882513/1000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HMg-R3.26866_q0_s1_none | -14392663184393/675000000000 Ha/e | -187104621397109/675000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HNO-quest_q0_s0_none | -446213891833821/16000000000000 Ha/e | -446213891833821/1000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/HNa-R3.56667_q0_s0_none | -740427097682231/38880000000000 Ha/e | -740427097682231/3240000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/Li2-R5.05086_q0_s0_none | -208460982916651/30375000000000 Ha/e | -208460982916651/5062500000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/Li2-R5.051_q0_s0_augccpcv5z | -3335379727560571/486000000000000 Ha/e | -3335379727560571/81000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/Li2-R5.051_q0_s0_augccpcvqz | -3335379727560571/486000000000000 Ha/e | -3335379727560571/81000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/Li2-R5.051_q0_s0_none | -3335379727560571/486000000000000 Ha/e | -3335379727560571/81000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R1.6_q0_s0_none | -157360237/7000000 Ha/e | -157360237/500000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R1.7548_q0_s0_none | -39677834985297/1750000000000 Ha/e | -39677834985297/125000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R1.9097_q0_s0_none | -39960836277031/1750000000000 Ha/e | -39960836277031/125000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R2.0645_q0_s0_none | -321611099/14000000 Ha/e | -321611099/1000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R2.068_q0_s0_augccpcv5z | -321651083284347/14000000000000 Ha/e | -321651083284347/1000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R2.068_q0_s0_augccpcvqz | -321651083284347/14000000000000 Ha/e | -321651083284347/1000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R2.068_q0_s0_none | -321651083284347/14000000000000 Ha/e | -321651083284347/1000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R2.07927_q0_s0_none | -321779460033589/14000000000000 Ha/e | -321779460033589/1000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R2.2194_q0_s0_none | -80816746406987/3500000000000 Ha/e | -80816746406987/250000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R2.3742_q0_s0_none | -324706887043523/14000000000000 Ha/e | -324706887043523/1000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R2.48_q0_s0_none | -325587409483901/14000000000000 Ha/e | -325587409483901/1000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R2.529_q0_s0_none | -65194094800003/2800000000000 Ha/e | -65194094800003/200000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R2.6839_q0_s0_none | -163544131230773/7000000000000 Ha/e | -163544131230773/500000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R2.8387_q0_s0_none | -41010513795459/1750000000000 Ha/e | -41010513795459/125000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R2.9935_q0_s0_none | -328976939517287/14000000000000 Ha/e | -328976939517287/1000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R3.1484_q0_s0_none | -329781949409869/14000000000000 Ha/e | -329781949409869/1000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R3.3032_q0_s0_none | -330511489625049/14000000000000 Ha/e | -330511489625049/1000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R3.36_q0_s0_none | -330762140666669/14000000000000 Ha/e | -330762140666669/1000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R3.4581_q0_s0_none | -331175697880627/14000000000000 Ha/e | -331175697880627/1000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R3.6129_q0_s0_none | -66356594800007/2800000000000 Ha/e | -66356594800007/200000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R3.7677_q0_s0_none | -41542542126713/1750000000000 Ha/e | -41542542126713/125000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R3.9226_q0_s0_none | -166426848842113/7000000000000 Ha/e | -166426848842113/500000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R4.0774_q0_s0_none | -83332017234189/3500000000000 Ha/e | -83332017234189/250000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R4.2323_q0_s0_none | -83441932524401/3500000000000 Ha/e | -83441932524401/250000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R4.24_q0_s0_none | -333788870226453/14000000000000 Ha/e | -333788870226453/1000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R4.3871_q0_s0_none | -33417635635297/1400000000000 Ha/e | -33417635635297/100000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R4.5419_q0_s0_none | -66911424345459/2800000000000 Ha/e | -66911424345459/200000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R4.6968_q0_s0_none | -41864097711539/1750000000000 Ha/e | -41864097711539/125000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R4.8516_q0_s0_none | -83811434989369/3500000000000 Ha/e | -83811434989369/250000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R5.0065_q0_s0_none | -335558102865991/14000000000000 Ha/e | -335558102865991/1000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R5.12_q0_s0_none | -671550323/28000000 Ha/e | -671550323/2000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R5.1613_q0_s0_none | -83962931/3500000 Ha/e | -83962931/250000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R5.3161_q0_s0_none | -84032060247579/3500000000000 Ha/e | -84032060247579/250000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R5.471_q0_s0_none | -336389106075517/14000000000000 Ha/e | -336389106075517/1000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R5.6258_q0_s0_none | -336635611614727/14000000000000 Ha/e | -336635611614727/1000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R5.7806_q0_s0_none | -84217227875007/3500000000000 Ha/e | -84217227875007/250000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R5.9355_q0_s0_none | -337090039217419/14000000000000 Ha/e | -337090039217419/1000000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R6.0903_q0_s0_none | -168649961576277/7000000000000 Ha/e | -168649961576277/500000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R6.2452_q0_s0_none | -168749699809921/7000000000000 Ha/e | -168749699809921/500000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R6.4_q0_s0_none | -42211153/1750000 Ha/e | -42211153/125000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/N2-R6_q0_s0_none | -168589403666683/7000000000000 Ha/e | -168589403666683/500000000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |
| Molecule/O2-R2.28241_q0_s2_none | -122698522596499/4500000000000 Ha/e | -122698522596499/281250000000 | MOLECULE-UNITED-ATOM | ready, original molecular transfer; atomic proof attribution in package |

### Independently audited molecular continuum spin refinements (2026-12-25 UTC)

The independent audit reproduced all 213 original totals, 1,149 nuclear pairs and 147 exact determinant checks. Refilling the proven orbital floors for the target spin sector rather than transferring the spin-zero energy tightens 32 lower bounds without changing the nuclear proof. [Complete audit, source hashes, witnesses and code](https://github.com/jjoshua2/open-problems/tree/a9d75653255d8bdbb4f4e42f24a2c69c2afaead6/research/certified-molecule-united-atom-audit).

| QMBL instance | Certified physical lower E/electron | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Molecule/B2-R3.00504_q0_s2_none | -8465841855157/607500000000 Ha/e | -8465841855157/60750000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/BeO-R3.515_q0_s2_none | -1124041259456531/60750000000000 Ha/e | -1124041259456531/5062500000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/BeO-R4.015_q0_s2_none | -225956152101949/12150000000000 Ha/e | -225956152101949/1012500000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/BeO-R4.515_q0_s2_none | -1134249054242057/60750000000000 Ha/e | -1134249054242057/5062500000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/BeO-R5.015_q0_s2_none | -1137826362185333/60750000000000 Ha/e | -1137826362185333/5062500000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/BeO-R5.515_q0_s2_none | -1140755019549731/60750000000000 Ha/e | -1140755019549731/5062500000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/BeO-R6.015_q0_s2_none | -1143196784584109/60750000000000 Ha/e | -1143196784584109/5062500000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/BeO-R6.515_q0_s2_none | -1145263758362099/60750000000000 Ha/e | -1145263758362099/5062500000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/BeO-R7.015_q0_s2_none | -1147036081566041/60750000000000 Ha/e | -1147036081566041/5062500000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/BeO-R7.515_q0_s2_none | -229714513337131/12150000000000 Ha/e | -229714513337131/1012500000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/BeO-R8.015_q0_s2_none | -229983470121013/12150000000000 Ha/e | -229983470121013/1012500000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/BeO-R8.515_q0_s2_none | -1151104203353573/60750000000000 Ha/e | -1151104203353573/5062500000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/BeO-R9.015_q0_s2_none | -1152159402996377/60750000000000 Ha/e | -1152159402996377/5062500000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/C2-R1.88066_q0_s2_none | -53661087462271/3037500000000 Ha/e | -53661087462271/253125000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/C2-R2.11574_q0_s2_none | -4335957087500417/243000000000000 Ha/e | -4335957087500417/20250000000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/C2-R2.11725_q0_s2_none | -4336203114437207/243000000000000 Ha/e | -4336203114437207/20250000000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/C2-R2.23328_q0_s2_none | -217704593122801/12150000000000 Ha/e | -217704593122801/1012500000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/C2-R2.23422_q0_s2_none | -4354229909461559/243000000000000 Ha/e | -4354229909461559/20250000000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/C2-R2.34912_q0_s2_none | -68284197581963/3796875000000 Ha/e | -68284197581963/316406250000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/C2-R2.35082_q0_s2_none | -1092603289978961/60750000000000 Ha/e | -1092603289978961/5062500000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/C2-R2.46836_q0_s2_none | -219259002404689/12150000000000 Ha/e | -219259002404689/1012500000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/C2-R2.46874_q0_s2_none | -17540901048323/972000000000 Ha/e | -17540901048323/81000000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/C2-R2.5859_q0_s2_none | -879720898378447/48600000000000 Ha/e | -879720898378447/4050000000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/C2-R2.58609_q0_s2_none | -879725018412343/48600000000000 Ha/e | -879725018412343/4050000000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/C2-R2.82098_q0_s2_none | -221104863426931/12150000000000 Ha/e | -221104863426931/1012500000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/C2-R2.82193_q0_s2_none | -4422183795205637/243000000000000 Ha/e | -4422183795205637/20250000000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/C2-R3.05474_q0_s2_none | -2220936237481003/121500000000000 Ha/e | -2220936237481003/10125000000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/C2-R3.05607_q0_s2_none | -4441975771855577/243000000000000 Ha/e | -4441975771855577/20250000000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/C2-R3.29115_q0_s2_none | -222950724449173/12150000000000 Ha/e | -222950724449173/1012500000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/C2-R3.29379_q0_s2_none | -4459192403298971/243000000000000 Ha/e | -4459192403298971/20250000000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/C2-R3.52453_q0_s2_none | -2236840808469577/121500000000000 Ha/e | -2236840808469577/10125000000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |
| Molecule/C2-R3.52623_q0_s2_none | -1118445344290349/60750000000000 Ha/e | -1118445344290349/5062500000000 | MOLECULE-SPIN-REFILL | ready, independent audit refinement; source attribution in proof package |

### Heavier interacting united-atom molecular transfer (2026-12-25 UTC)

Exact target-spin orbital floors for seven atomic sectors, 37 molecules, 669 pairs. [Complete witnesses and independent replay](https://github.com/jjoshua2/open-problems/tree/05a37882e19bdc2eda4820c90af1da4adf0c9a3b/research/certified-molecule-united-atom-large). Physical units Ha/electron; storage totals Ha including nuclear repulsion.

| QMBL instance | Certified physical lower E/electron | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Molecule/C2H2O2-quest_q0_s0_none | -513510013369729/7500000000000 Ha/e | -513510013369729/250000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/C2H7N-bh76rkt19_q0_s2_none | -90694258644253/1625000000000 Ha/e | -90694258644253/62500000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/C2H8-s22n8_q0_s0_none | -192495732689457/5000000000000 Ha/e | -192495732689457/250000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/C4H6-g7e886a_q0_s0_augccpcvqz | -1019716259561581/15000000000000 Ha/e | -1019716259561581/500000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/C4H6-g7e886a_q0_s0_none | -1019716259561581/15000000000000 Ha/e | -1019716259561581/500000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/C4H6-quest_q0_s0_none | -1026064527412871/15000000000000 Ha/e | -1026064527412871/500000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/C4H6-s22n16_q0_s0_none | -690275941482233/10000000000000 Ha/e | -2070827824446699/1000000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/CH3F2-bh76fch3fcomp_q-1_s0_none | -80890113963187/1400000000000 Ha/e | -80890113963187/50000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/CH3F2-bh76fch3fts_q-1_s0_none | -1615798382698999/28000000000000 Ha/e | -1615798382698999/1000000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/CH3NO-bbmep00_q0_s0_none | -592597666285951/12000000000000 Ha/e | -592597666285951/500000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/CH3NO-bbmep01_q0_s0_none | -1185237829929361/24000000000000 Ha/e | -1185237829929361/1000000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/CH3NO-bbmep02_q0_s0_none | -592706106743293/12000000000000 Ha/e | -592706106743293/500000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/CH3NO-bbmep03_q0_s0_none | -197613758108687/4000000000000 Ha/e | -592841274326061/500000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/CH3NO-bbmep04_q0_s0_none | -11862367501867/240000000000 Ha/e | -11862367501867/10000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/CH3NO-bbmep05_q0_s0_none | -593767076762477/12000000000000 Ha/e | -593767076762477/500000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/CH3NO-bbmep06_q0_s0_none | -1186226729093041/24000000000000 Ha/e | -1186226729093041/1000000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/CH3NO-bbmep07_q0_s0_none | -148315168323937/3000000000000 Ha/e | -148315168323937/125000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/CH3NO-bbmep08_q0_s0_none | -1187857201131859/24000000000000 Ha/e | -1187857201131859/1000000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/CH3NO-bbmep09_q0_s0_none | -1188825623203129/24000000000000 Ha/e | -1188825623203129/1000000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/CH3NO-bbmep10_q0_s0_none | -49533184054863/1000000000000 Ha/e | -148599552164589/125000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/CH3NO-bbmep11_q0_s0_none | -594111901418969/12000000000000 Ha/e | -594111901418969/500000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/CH3NO-bbmep12_q0_s0_none | -1188308145496051/24000000000000 Ha/e | -1188308145496051/1000000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/CH3NO-bbmep13_q0_s0_none | -237732105369239/4800000000000 Ha/e | -237732105369239/200000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/CH3NO-bbmep14_q0_s0_none | -594489635280877/12000000000000 Ha/e | -594489635280877/500000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/CH3NO-bbmep15_q0_s0_none | -396430014183951/8000000000000 Ha/e | -1189290042551853/1000000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/CH3NO-bbmep16_q0_s0_none | -1189815497690803/24000000000000 Ha/e | -1189815497690803/1000000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/CH3NO-bbmep17_q0_s0_none | -1190018212377703/24000000000000 Ha/e | -1190018212377703/1000000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/CH3NO-bbmep18_q0_s0_none | -595082137591271/12000000000000 Ha/e | -595082137591271/500000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/CH3NO-bbmep19_q0_s0_none | -297566420367691/6000000000000 Ha/e | -297566420367691/250000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/CH3NO-quest_q0_s0_none | -395210321830973/8000000000000 Ha/e | -1185630965492919/1000000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/H4O2-s22n2_q0_s0_none | -774320622795429/20000000000000 Ha/e | -774320622795429/1000000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/HN2O-bh76n2ohts_q0_s1_none | -534423625690511/11500000000000 Ha/e | -534423625690511/500000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/HN3-w411_q0_s0_none | -239497144355101/5500000000000 Ha/e | -239497144355101/250000000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/O3-ga30829_q0_s0_augccpcv5z | -6190636775837/125000000000 Ha/e | -18571910327511/15625000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/O3-ga30829_q0_s0_augccpcvqz | -6190636775837/125000000000 Ha/e | -18571910327511/15625000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/O3-ga30829_q0_s0_none | -6190636775837/125000000000 Ha/e | -18571910327511/15625000000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |
| Molecule/O3-w411_q0_s0_none | -2318442861199/46875000000 Ha/e | -2318442861199/1953125000 | MOLECULE-UNITED-LARGE | ready, original exact spin-specific continuum transfer |

### Geometry-resolved molecular IMS localization (2026-12-25 UTC)

Explicit spatial localization around two nuclear groups, with exact gradient cost, cross-attraction bound and Pauli occupancy in every spin allocation. All-electron continuum, exact rational replay; 142 existing molecule bounds improved, 75 losing cases retained. [Full witness package and independent replay](https://github.com/jjoshua2/open-problems/tree/c4532457ea2e90eeef72850462426a3717c9e237/research/certified-molecule-ims-localization). Values are Ha/electron and total Ha including nuclear repulsion.

| QMBL instance | Certified physical lower E/electron | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Molecule/B2-R3.00504_q0_s2_none | -2522370360203963691158375987427933003518057199/205438877424185663876003888388476590000000000 Ha/e | -2522370360203963691158375987427933003518057199/20543887742418566387600388838847659000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/Be2-R4.64873_q0_s0_none | -21734010439217532455090414223719604898523323/2836398586900815669137554894854900000000000 Ha/e | -21734010439217532455090414223719604898523323/354549823362601958642194361856862500000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/BeO-R2.515_q0_s0_none | -1031813342857406779/56927025000000000 Ha/e | -1031813342857406779/4743918750000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/BeO-R2.615_q0_s0_none | -91262834523823661/5128668750000000 Ha/e | -91262834523823661/427389062500000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/BeO-R2.715_q0_s0_none | -32725626450004389437/1868605537500000000 Ha/e | -32725626450004389437/155717128125000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/BeO-R2.815_q0_s0_none | -14449271854168360441/836996265625000000 Ha/e | -43347815562505081323/209249066406250000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/BeO-R2.915_q0_s0_none | -122305728166694255973/7180155125000000000 Ha/e | -366917184500082767919/1795038781250000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/BeO-R3.015_q0_s0_none | -19383012225003626233/1152186018750000000 Ha/e | -19383012225003626233/96015501562500000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/BeO-R3.115_q0_s0_none | -557848995500085449119/33621674625000000000 Ha/e | -557848995500085449119/2801806218750000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/BeO-R3.215_q0_s0_none | -393925319541744712951/24018802843750000000 Ha/e | -1181775958625234138853/6004700710937500000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/BeO-R3.315_q0_s0_none | -414577682875067195921/25536211593750000000 Ha/e | -414577682875067195921/2128017632812500000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/BeO-R3.415_q0_s0_none | -5229452954500924971983/325201144125000000000 Ha/e | -5229452954500924971983/27100095343750000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/BeO-R3.515_q0_s2_none | -165573998937515917941/10440165125000000000 Ha/e | -496721996812547753823/2610041281250000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/BeO-R4.015_q0_s0_none | -355275231883393018669/23156703212500000000 Ha/e | -1065825695650179056007/5789175803125000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/BeO-R4.015_q0_s2_none | -4781632956250829267/314344387500000000 Ha/e | -4781632956250829267/26195365625000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/BeO-R4.515_q0_s2_none | -29250296031252307381/1987559437500000000 Ha/e | -29250296031252307381/165629953125000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/BeO-R5.015_q0_s2_none | -8788263070313092741/613036734375000000 Ha/e | -8788263070313092741/51086394531250000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/BeO-R5.515_q0_s2_none | -10067595577064711598191/717647233875000000000 Ha/e | -10067595577064711598191/59803936156250000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/BeO-R6.015_q0_s2_none | -490062764148545224001/35569683703125000000 Ha/e | -490062764148545224001/2964140308593750000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/BeO-R6.515_q0_s2_none | -13591088352062988181639/1001495083875000000000 Ha/e | -13591088352062988181639/83457923656250000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/BeO-R7.015_q0_s2_none | -2592723602427230453321/193519209812500000000 Ha/e | -7778170807281691359963/48379802453125000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/BeO-R7.515_q0_s2_none | -90550082702894693819/6833502225000000000 Ha/e | -90550082702894693819/569458518750000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/BeO-R8.015_q0_s2_none | -279464047756293703193/21295634587500000000 Ha/e | -279464047756293703193/1774636215625000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/BeO-R8.515_q0_s2_none | -16287515312826752593/1251848025390625000 Ha/e | -48862545938480257779/312962006347656250 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/BeO-R9.015_q0_s2_none | -579804442093799669899/44901799312500000000 Ha/e | -579804442093799669899/3741816609375000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2-R2.23328_q0_s0_none | -254484731872198118402405632641416236208457/14183294458182005445440972218409375000000 Ha/e | -763454195616594355207216897924248708625371/3545823614545501361360243054602343750000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2-R2.23422_q0_s0_none | -5658540268297608946606886180294722562994014507/315451076239561547674599718374139000000000000 Ha/e | -16975620804892826839820658540884167688982043521/78862769059890386918649929593534750000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2-R2.34804_q0_s0_none | -2183896415192679872541089698516661637756130569/125427539132810635648504725836779000000000000 Ha/e | -6551689245578039617623269095549984913268391707/31356884783202658912126181459194750000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2-R2.34912_q0_s0_none | -197944858395945177703947842244094800220276919/11371616227154942790126722312799750000000000 Ha/e | -197944858395945177703947842244094800220276919/947634685596245232510560192733312500000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2-R2.34912_q0_s2_none | -197944858395945177703947842244094800220276919/11371616227154942790126722312799750000000000 Ha/e | -197944858395945177703947842244094800220276919/947634685596245232510560192733312500000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2-R2.35082_q0_s0_none | -54688653317955145803512072246143497676660791987/3143112345303491131457496151932668687500000000 Ha/e | -164065959953865437410536216738430493029982375961/785778086325872782864374037983167171875000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2-R2.35082_q0_s2_none | -54688653317955145803512072246143497676660791987/3143112345303491131457496151932668687500000000 Ha/e | -164065959953865437410536216738430493029982375961/785778086325872782864374037983167171875000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2-R2.46836_q0_s2_none | -610643753302180602260037568787671453900381/36096680840594794562918714559928125000000 Ha/e | -610643753302180602260037568787671453900381/3008056736716232880243226213327343750000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2-R2.46874_q0_s2_none | -2886630164612360035888236876486731712509733/170650713666363623293454460577852000000000 Ha/e | -8659890493837080107664710629460195137529199/42662678416590905823363615144463000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2-R2.5859_q0_s2_none | -2006284395891435752563013266510803712947853779/121701310010151235909921231101810200000000000 Ha/e | -6018853187674307257689039799532411138843561337/30425327502537808977480307775452550000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2-R2.58609_q0_s2_none | -200649766512788071085674455253737237503996302539/12171909804827708601814970677749147800000000000 Ha/e | -601949299538364213257023365761211712511988907617/3042977451206927150453742669437286950000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2-R2.82098_q0_s2_none | -4108998107404263353238658165866896077159951/261120102532905409669849657824525000000000 Ha/e | -4108998107404263353238658165866896077159951/21760008544408784139154138152043750000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2-R2.82193_q0_s2_none | -2631047119174553618420719286746866822360655111/167228832966162889126784762023029000000000000 Ha/e | -2631047119174553618420719286746866822360655111/13935736080513574093898730168585750000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2-R3.05474_q0_s2_none | -577886246632173935037808629739222584798821111/38273527028852571107889433143370500000000000 Ha/e | -577886246632173935037808629739222584798821111/3189460585737714258990786095280875000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2-R3.05607_q0_s2_none | -740174556112792773757819329775519258122900139/49032552586734470956455134899101000000000000 Ha/e | -740174556112792773757819329775519258122900139/4086046048894539246371261241591750000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2-R3.29115_q0_s0_none | -41406590854567879040382150552798197951755019/2843307783136080551565412473594262500000000 Ha/e | -41406590854567879040382150552798197951755019/236942315261340045963784372799521875000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2-R3.29115_q0_s2_none | -258791192841049296411149675759397909064739099/17770673644600509926729520715533262500000000 Ha/e | -258791192841049296411149675759397909064739099/1480889470383375827227460059627771875000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2-R3.29379_q0_s2_none | -3316605628105429218791374733814458154513866833/227830468386157385822482002539589000000000000 Ha/e | -3316605628105429218791374733814458154513866833/18985872365513115485206833544965750000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2-R3.52453_q0_s2_none | -1841237192147391996507220364746552121045917721/130434139466719424929879252388194500000000000 Ha/e | -1841237192147391996507220364746552121045917721/10869511622226618744156604365682875000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2-R3.52623_q0_s0_none | -11516393501508535202615111480136650449679124959/816000320415329729190564818480132156250000000 Ha/e | -11516393501508535202615111480136650449679124959/68000026701277477432547068206677679687500000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2-R3.52623_q0_s2_none | -11516393501508535202615111480136650449679124959/816000320415329729190564818480132156250000000 Ha/e | -11516393501508535202615111480136650449679124959/68000026701277477432547068206677679687500000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H4-g1e449c_q0_s0_none | -18168201890663260759297866676237800787607645619195754383188041/834545961317425562196851309597501294724271403188000000000000 Ha/e | -18168201890663260759297866676237800787607645619195754383188041/52159122582339097637303206849843830920266962699250000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H4-g23ad13_q0_s0_none | -908379732843594599861855588208863307585587335316782962500231/41727298065871278109842565479875064736213570159400000000000 Ha/e | -908379732843594599861855588208863307585587335316782962500231/2607956129116954881865160342492191546013348134962500000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H4-g3fefc6_q0_s0_augccpcv5z | -106818306952706446343539105229/4883745121412157000000000000 Ha/e | -106818306952706446343539105229/305234070088259812500000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H4-g3fefc6_q0_s0_augccpcvqz | -106818306952706446343539105229/4883745121412157000000000000 Ha/e | -106818306952706446343539105229/305234070088259812500000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H4-g3fefc6_q0_s0_none | -106818306952706446343539105229/4883745121412157000000000000 Ha/e | -106818306952706446343539105229/305234070088259812500000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H4-g46673b_q0_s0_none | -18167741754928423950492254813753027991097204460158868626198851/834545961317425562196851309597501294724271403188000000000000 Ha/e | -18167741754928423950492254813753027991097204460158868626198851/52159122582339097637303206849843830920266962699250000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H4-g8ec7c6_q0_s0_none | -36335851932122378281054804834566137765404582865703922156500659/1669091922634851124393702619195002589448542806376000000000000 Ha/e | -36335851932122378281054804834566137765404582865703922156500659/104318245164678195274606413699687661840533925398500000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H4-g9284b5_q0_s0_none | -18168106910284298250684702016439408267649398209062158899722151/834545961317425562196851309597501294724271403188000000000000 Ha/e | -18168106910284298250684702016439408267649398209062158899722151/52159122582339097637303206849843830920266962699250000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H4-gb537ba_q0_s0_none | -7267041909415597289747949323110432238458416103345419627886117/333818384526970224878740523839000517889708561275200000000000 Ha/e | -7267041909415597289747949323110432238458416103345419627886117/20863649032935639054921282739937532368106785079700000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H4-gc2381d_q0_s0_none | -18167554175536550455042640690562895820625886618768711127983627/834545961317425562196851309597501294724271403188000000000000 Ha/e | -18167554175536550455042640690562895820625886618768711127983627/52159122582339097637303206849843830920266962699250000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H4-gf241c7_q0_s0_none | -7267305362986459374524570263329370164338853524911771962395137/333818384526970224878740523839000517889708561275200000000000 Ha/e | -7267305362986459374524570263329370164338853524911771962395137/20863649032935639054921282739937532368106785079700000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H4-quest_q0_s0_none | -8505536115969252468531923115447872990260884306932963118393012339/388661848424360518813599894483944968838198874102860500000000000 Ha/e | -8505536115969252468531923115447872990260884306932963118393012339/24291365526522532425849993405246560552387429631428781250000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H4-w411_q0_s0_none | -4935201204041884500519159909018595132054451947904891260354737489289483719583218749/225546705816610508113759138443297596929605288212902305360053934441784000000000000 Ha/e | -4935201204041884500519159909018595132054451947904891260354737489289483719583218749/14096669113538156757109946152706099808100330513306394085003370902611500000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H5-bh76c2h5_q0_s1_none | -35835650545279333841457968533098486470064217/1590216012771900057917997233746500000000000 Ha/e | -35835650545279333841457968533098486470064217/93542118398347062230470425514500000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H5-bh76c2h5ts_q0_s1_none | -13717004459903719450598974217394767319391686833614363/579497870973353751900437548026538650466725000000000 Ha/e | -13717004459903719450598974217394767319391686833614363/34088110057256103052966914589796391203925000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H6-bbmep00_q0_s0_none | -9690089791247446927873366746445085193427540161968073420042630193971172423639993665909277219/406202390536270716774793954938557644670816618541658305337419852697315175367171843750000000 Ha/e | -9690089791247446927873366746445085193427540161968073420042630193971172423639993665909277219/22566799474237262043044108607697646926156478807869905852078880705406398631509546875000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H6-bbmep01_q0_s0_none | -11316206716071932286912532867086704396495122936354279447901069241764517284335696385755784897696647655375011017069393566171335486349684777650677159380681/475689803975738276462046835743339860692918641631439935118304177146839219389388995699241592278223175932596909103970310347852024825174575898000000000000 Ha/e | -11316206716071932286912532867086704396495122936354279447901069241764517284335696385755784897696647655375011017069393566171335486349684777650677159380681/26427211331985459803447046430185547816273257868413329728794676508157734410521610872180088459901287551810939394665017241547334712509698661000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H6-bbmep02_q0_s0_none | -10481864583034888174983720589742254882312146031202560864637800716175430437746441905455345097861806596328355014009905220312861823917995807797349029699/441496970156309876082727545577987576289176882655358397917082262907520364510187014847549407469159827144656286468817748237159642720695282000000000000 Ha/e | -10481864583034888174983720589742254882312146031202560864637800716175430437746441905455345097861806596328355014009905220312861823917995807797349029699/24527609453128326449040419198777087571620937925297688773171236828195575806121500824863855970508879285814238137156541568731091262260849000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H6-bbmep03_q0_s0_none | -319893667304705123432183390791843386593396537626508917675320729783056911673004279110176876413390784025376029287431530801101227804887768723439919/13430424774667123730150822689119136955424485423807230994117500078910462686015032530177494938670741618786421760376172428551086617543875000000000 Ha/e | -319893667304705123432183390791843386593396537626508917675320729783056911673004279110176876413390784025376029287431530801101227804887768723439919/746134709703729096119490149395507608634693634655957277450972226606136815889724029454305274370596756599245653354231801586171478752437500000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H6-bbmep04_q0_s0_none | -16867971826777867047917454267828804304028535619615521785691054675467797514937043688086050278570669570106352201934119328863894389591062929/700762336028297339002704283686117613959801171327169582164661601399325028564579673333344639177478642530633257412199886122183250000000000 Ha/e | -16867971826777867047917454267828804304028535619615521785691054675467797514937043688086050278570669570106352201934119328863894389591062929/38931240890460963277928015760339867442211176184842754564703422299962501586921092962963591065415480140590736522899993673454625000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H6-bbmep05_q0_s0_none | -33742872286148473620215215492437109153753290187083379006600868761871721710243592338256373306983736371420369833582014317571089346032348339018249042878927/1370372147577212755345266273050459954445268446121928171802147801124920529143103524769978459362592474081967035965642481895608658851252156014000000000000 Ha/e | -33742872286148473620215215492437109153753290187083379006600868761871721710243592338256373306983736371420369833582014317571089346032348339018249042878927/76131785976511819741403681836136664135848247006773787322341544506940029396839084709443247742366248560109279775869026771978258825069564223000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H6-bbmep06_q0_s0_none | -13230742436890798949098075827396040991163900943270608197984919290888951073534153549948635665871568254472923109938747706891264126123864286617223572795361/534221437934204583643275882596010601227650656831048668944463841658101966666589412107910418170581834741391142021153902792555323085784434493500000000000 Ha/e | -13230742436890798949098075827396040991163900943270608197984919290888951073534153549948635665871568254472923109938747706891264126123864286617223572795361/29678968774122476869070882366445033401536147601724926052470213425450109259254967339328356565032324152299507890064105710697517949210246360750000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H6-bbmep07_q0_s0_none | -14365459854524075162020306313471209193779370589320496757170240605296812691302730549136738906694794660943840608803243388642744610665559352744048427/565687023957741118893108294071067057332459727094065313848407090821529669121876077144349628436742236179806026868057637892686070530194000000000000 Ha/e | -43096379563572225486060918940413627581338111767961490271510721815890438073908191647410216720084383982831521826409730165928233831996678058232145281/94281170659623519815518049011844509555409954515677552308067848470254944853646012857391604739457039363301004478009606315447678421699000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H6-bbmep08_q0_s0_none | -9199244207412501718264422534697847864336031299860530633251573203165937615202573864124801837992579390153186310751893707427862883273687345813028843613967499/349572571557058635042488864621999915513180690480841489865523275138635106207793070914974076695906208223588161823762456469794247189455051350818800000000000 Ha/e | -9199244207412501718264422534697847864336031299860530633251573203165937615202573864124801837992579390153186310751893707427862883273687345813028843613967499/19420698419836590835693825812333328639621149471157860548084626396590839233766281717498559816439233790199342323542358692766347066080836186156600000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H6-bbmep09_q0_s0_none | -4685318432537348836379633678825272463860752018972426901463771840148480730109790780228129286467981201688794218562545093318256896955179897086122740273/182884474937194625097149504248065590057840853791696469381418933750990681457177853721365543698693976693868394389551135300040441508360682000000000000 Ha/e | -4685318432537348836379633678825272463860752018972426901463771840148480730109790780228129286467981201688794218562545093318256896955179897086122740273/10160248607621923616508305791559199447657825210649803854523274097277260080954325206742530205482998705214910799419507516668913417131149000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H6-bbmep10_q0_s0_none | -1500797297001066608538117514486463517452842427609112540003275220264106343399762601336329725322986577727410745342715901807829990471123503283776789/58780362088756151832312539894012803457286749360337853872718492399361847507009627750515971390479472908169184059639091439426913359157650000000000 Ha/e | -1500797297001066608538117514486463517452842427609112540003275220264106343399762601336329725322986577727410745342715901807829990471123503283776789/3265575671597563990684029994111822414293708297796547437373249577742324861500534875028665077248859606009399114424393968857050742175425000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H6-bbmep11_q0_s0_none | -1109210743791136615379897874482996634769853793779911457748482356356698093301703902495148275420060365559674912563596726574767729236030426145823/43422052909593581927532888482528733700684449245013018622545536248913393611852843380770432876215805725301421705396355846737225426000000000000 Ha/e | -1109210743791136615379897874482996634769853793779911457748482356356698093301703902495148275420060365559674912563596726574767729236030426145823/2412336272755198995974049360140485205593580513611834367919196458272966311769602410042801826456433651405634539188686435929845857000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H6-bbmep12_q0_s0_none | -476165028650829363598306763186694831458984796918441378271222575717217607767913801812074903297871081803672728651006429847619431503782142090254840799/18743007196575148655951497807168122559589218508686242956400123519831013199351020617803490709444486392531152011144395642111796703573214000000000000 Ha/e | -476165028650829363598306763186694831458984796918441378271222575717217607767913801812074903297871081803672728651006429847619431503782142090254840799/1041278177587508258663972100398229031088289917149235719800006862212834066630612256544638372746915910696175111730244202339544261309623000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H6-bbmep13_q0_s0_none | -21162927682725338313630299116788124071371308595535399829479875264988726154299628722116260678812302983440420200682631812132777151033755575123155852741/836769644896477223570470552490236151855109984946737812295068409611723133616656527518253613869265064441515606165051577912590281065500249000000000000 Ha/e | -21162927682725338313630299116788124071371308595535399829479875264988726154299628722116260678812302983440420200682631812132777151033755575123155852741/46487202494248734642803919582790897325283888052596545127503800533984618534258695973236311881625836913417533675836198772921682281416680500000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H6-bbmep14_q0_s0_none | -989776330491513512326552267888110069546185226970551118747311242987151371485215430917584977946957673494876682811163123933809068457034638425983198869/39290097774816757143760197136071727240059092623988929335608692006734864030420698814294283053019354189852661507356123027049715278299144216704000000 Ha/e | -989776330491513512326552267888110069546185226970551118747311242987151371485215430917584977946957673494876682811163123933809068457034638425983198869/2182783209712042063542233174226207068892171812443829407533816222596381335023372156349682391834408566102925639297562390391650848794396900928000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H6-bbmep15_q0_s0_none | -192134263781829503512528537911011942386734987973154397094664453799271359045240559585343352996910447318578227321149061891404850235494712269011/7654060824555234338586697290884498555348103770587926384222467234651914804886072738371011332109749839183572740815433267999616654000000000000 Ha/e | -192134263781829503512528537911011942386734987973154397094664453799271359045240559585343352996910447318578227321149061891404850235494712269011/425225601364179685477038738382472141963783542810440354679025957480661933604781818798389518450541657732420707823079625999978703000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H6-bbmep16_q0_s0_none | -104419157086511821353854562033802144626249028997292552241509558851921010652523022901021771309778732133749970155343693451841668245818453631901354132972244206079/4170155632474762343521153390280782114142642644430963026977101003328239080918697538884423030866175164819888630542436347100544376953681920688825502000000000000 Ha/e | -104419157086511821353854562033802144626249028997292552241509558851921010652523022901021771309778732133749970155343693451841668245818453631901354132972244206079/231675312915264574640064077237821228563480146912831279276505611296013282273260974382467946159231953601104923919024241505585798719648995593823639000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H6-bbmep17_q0_s0_none | -759272862557207606279753199868965627955641472299107396897005696165548800738964414259097794992279088485165079770721916146534604593450278864220910845095589308229/30378904731887370178468736481348949851501728717854157324193271097632511505813299739623180618056702254083089397643715391383593249611364121190853642000000000000 Ha/e | -759272862557207606279753199868965627955641472299107396897005696165548800738964414259097794992279088485165079770721916146534604593450278864220910845095589308229/1687716929549298343248263137852719436194540484325230962455181727646250639211849985534621145447594569671282744313539743965755180533964673399491869000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H6-bbmep18_q0_s0_none | -559356275594856038138347884495338549730837190100247583396505162615123781078424400601193984733129388883849056323974651045959299776776311172903247485290333/22412538177416209233592673216937222458660376815680642540122262809261885693651685535051532115870664900189496127813642159383347355790481576161200000000000 Ha/e | -559356275594856038138347884495338549730837190100247583396505162615123781078424400601193984733129388883849056323974651045959299776776311172903247485290333/1245141009856456068532926289829845692147798711982257918895681267181215871869538085280640673103925827788305340434091231076852630877248976453400000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/C2H6-bbmep19_q0_s0_none | -111083237639133800683664849557263831122245513801604875085863321913686880086454912752743320215647395053184841707920982393295729532498579110522334283246089617175409/4456564995190471662741610898544413880407111190262533182684046725134723205637015160614023771929698283366278455191728809138687314904428027569101487897000000000000 Ha/e | -111083237639133800683664849557263831122245513801604875085863321913686880086454912752743320215647395053184841707920982393295729532498579110522334283246089617175409/247586944177248425707867272141356326689283955014585176815780373618595733646500842256334653996094349075904358621762711618815961939134890420505638216500000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/CH2O-quest_q0_s0_none | -73715872811056406239897209747120086287788800445893668338924293/3079366453090714918035232933165729432489771001232000000000000 Ha/e | -73715872811056406239897209747120086287788800445893668338924293/192460403318169682377202058322858089530610687577000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/CH5N-bh76rkt18_q0_s2_none | -3208695643780448426109017766161161876037322514172557681988189342917/143490377104433810801430886034623146031625706457517658000000000000 Ha/e | -3208695643780448426109017766161161876037322514172557681988189342917/7971687616912989488968382557479063668423650358750981000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/CH5N-gbc120a_q0_s0_augccpcvqz | -40656526608066566991838265265087184498580820457893887401334432079365973101645052515750522032998899/1655280751399883624714054995513321625278094218556691094469687104477398337130329605894000000000000 Ha/e | -40656526608066566991838265265087184498580820457893887401334432079365973101645052515750522032998899/91960041744437979150780833084073423626560789919816171914982616915411018729462755883000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/CH5N-gbc120a_q0_s0_none | -40656526608066566991838265265087184498580820457893887401334432079365973101645052515750522032998899/1655280751399883624714054995513321625278094218556691094469687104477398337130329605894000000000000 Ha/e | -40656526608066566991838265265087184498580820457893887401334432079365973101645052515750522032998899/91960041744437979150780833084073423626560789919816171914982616915411018729462755883000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/CHF-quest_q0_s0_none | -49843588889499411575049159557848347523850670683757748736894540524951/2060901026591652809864348985080315580321665151870431658880000000000 Ha/e | -49843588889499411575049159557848347523850670683757748736894540524951/128806314161978300616521811567519723770104071991901978680000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/CHN-bh76hcn_q0_s0_none | -25942318679588881447830366460208987781/1223185978305779972393546000000000000 Ha/e | -25942318679588881447830366460208987781/87370427021841426599539000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/CHN-bh76hnc_q0_s0_none | -24790445287811289513147511913/1160490766533562800000000000 Ha/e | -24790445287811289513147511913/82892197609540200000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/CLiN-licn0_q0_s0_none | -142394954498416713116693537183606308851599472392713718390065358371/5841171356812906564386064896590725206787759578021258000000000000 Ha/e | -142394954498416713116693537183606308851599472392713718390065358371/365073209800806660274129056036920325424234973626328625000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/CLiN-licn1_q0_s0_none | -21268453338016924938163676591090055788264928501758902813750989323/872048041433689348564039961598902490981097017716514000000000000 Ha/e | -21268453338016924938163676591090055788264928501758902813750989323/54503002589605584285252497599931405686318563607282125000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/CLiN-licn2_q0_s0_none | -1242904899723086467777663678841523370915981488118932538456620651989/50940009786069950067735624531090870449599202055150864000000000000 Ha/e | -1242904899723086467777663678841523370915981488118932538456620651989/3183750611629371879233476533193179403099950128446929000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/CLiN-licn3_q0_s0_none | -1346643744757286441056432066585437256839447841176290945197280684459/55150648717636630909076484907229413422465375092649264000000000000 Ha/e | -1346643744757286441056432066585437256839447841176290945197280684459/3446915544852289431817280306701838338904085943290579000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/CLiN-licn4_q0_s0_none | -4368614102725531859970614270552970940430401553746480337686313291/178799059184347391663129533914668647063974351369852000000000000 Ha/e | -4368614102725531859970614270552970940430401553746480337686313291/11174941199021711978945595869666790441498396960615750000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/CO-R2.14209_q0_s0_none | -82755244818567586239800767871239755575826704679/3710712669490517269683870905607303062500000000 Ha/e | -82755244818567586239800767871239755575826704679/265050904963608376405990778971950218750000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/CO-R2.173_q0_s0_augccpcv5z | -54070033600354521833631/2443893378062500000000 Ha/e | -54070033600354521833631/174563812718750000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/CO-R2.173_q0_s0_augccpcvqz | -54070033600354521833631/2443893378062500000000 Ha/e | -54070033600354521833631/174563812718750000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/CO-R2.173_q0_s0_none | -54070033600354521833631/2443893378062500000000 Ha/e | -54070033600354521833631/174563812718750000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/F2-R2.66999_q0_s0_none | -6255702443987513414956901920523985774571918753/233915953992654688457995989772115250000000000 Ha/e | -18767107331962540244870705761571957323715756259/38985992332109114742999331628685875000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/HNO-quest_q0_s0_none | -55895665690908776625865460295682115444529018398776285742855948975051549/2240184271997745544912545575480907422663673387685182399504000000000000 Ha/e | -55895665690908776625865460295682115444529018398776285742855948975051549/140011516999859096557034098467556713916479586730323899969000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/Li2-R5.05086_q0_s0_none | -384528224472516342630753932306456630806680987/72547436881021939484315176884386375000000000 Ha/e | -1153584673417549027892261796919369892420042961/36273718440510969742157588442193187500000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/Li2-R5.051_q0_s0_augccpcv5z | -24610872164254505413227/4643293382000000000000 Ha/e | -73832616492763516239681/2321646691000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/Li2-R5.051_q0_s0_augccpcvqz | -24610872164254505413227/4643293382000000000000 Ha/e | -73832616492763516239681/2321646691000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/Li2-R5.051_q0_s0_none | -24610872164254505413227/4643293382000000000000 Ha/e | -73832616492763516239681/2321646691000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R2.0645_q0_s0_none | -278954905307018430951159209157128109/12411604578563995061943808532778368 Ha/e | -278954905307018430951159209157128109/886543184183142504424557752341312 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R2.068_q0_s0_augccpcv5z | -7638079036715347753/340186000000000000 Ha/e | -7638079036715347753/24299000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R2.068_q0_s0_augccpcvqz | -7638079036715347753/340186000000000000 Ha/e | -7638079036715347753/24299000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R2.068_q0_s0_none | -7638079036715347753/340186000000000000 Ha/e | -7638079036715347753/24299000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R2.07927_q0_s0_none | -17609633757517258967886970494445365132887432577/786848799555939941373281296670102000000000000 Ha/e | -17609633757517258967886970494445365132887432577/56203485682567138669520092619293000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R2.2194_q0_s0_none | -120726453954238699596477107185654010255571201751/5602797086368368207009365244537105500000000000 Ha/e | -120726453954238699596477107185654010255571201751/400199791883454871929240374609793250000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R2.3742_q0_s0_none | -17550160509890946334553590010009385334199543063/845519250780436920674297606659734000000000000 Ha/e | -122851123569236624341875130070065697339396801441/422759625390218460337148803329867000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R2.48_q0_s0_none | -116802312500031119/5766000000000000 Ha/e | -817616187500217833/2883000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R2.529_q0_s0_none | -961439347034463309777107180031830683949011447/47970031217481800081581685744017200000000000 Ha/e | -961439347034463309777107180031830683949011447/3426430801248700005827263267429800000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R2.6839_q0_s0_none | -41978456295527048466553590010593373178971474033/2160949011446410337631633714880347000000000000 Ha/e | -293849194068689339265875130074153612252800318231/1080474505723205168815816857440173500000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R2.8387_q0_s0_none | -4566296826223687437825182102047042254457951/241748178980228955671175858480750000000000 Ha/e | -31964077783565812064776274714329295781205657/120874089490114477835587929240375000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R2.9935_q0_s0_none | -247555548907438696183350676373108585966934587/13441997918834545608324661810614000000000000 Ha/e | -1732888842352070873283454734611760101768542109/6720998959417272804162330905307000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R3.1484_q0_s0_none | -418147506666325553213059313217192571883369441/23232049947970864445369406867846000000000000 Ha/e | -2927032546664278872491415192520348003183586087/11616024973985432222684703433923000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R3.3032_q0_s0_none | -1153965629552825056177731529670034294519462149/65467804370447454408324661810614000000000000 Ha/e | -1153965629552825056177731529670034294519462149/4676271740746246743451761557901000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R3.36_q0_s0_none | -92609781250010257/5292000000000000 Ha/e | -92609781250010257/378000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R3.4581_q0_s0_none | -1140391758355515061740221582888881812893359/65946012119728214433494521638000000000000 Ha/e | -7982742308488605432181551080222172690253513/32973006059864107216747260819000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R3.6129_q0_s0_none | -1064639542143809657480957336098431437968262227/62654734651404782764620187304890800000000000 Ha/e | -1064639542143809657480957336098431437968262227/4475338189386055911758584807492200000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R3.7677_q0_s0_none | -17801565166493840096830905307044015730177923613/1064690946930281145115504682622276750000000000 Ha/e | -124610956165456880677816337149308110111245465291/532345473465140572557752341311138375000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R3.9226_q0_s0_none | -19009044875132414539399583767089941881066357693/1153997918834547509744016649323627000000000000 Ha/e | -133063314125926901775797086369629593167464503851/576998959417273754872008324661813500000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R4.0774_q0_s0_none | -4051486394381780474911550468395104864641921/249380228928199831342351716961500000000000 Ha/e | -28360404760672463324380853278765734052493447/124690114464099915671175858480750000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R4.2323_q0_s0_none | -430934529136425031850468262225588361937593589/26868012486992715511342351716961500000000000 Ha/e | -3016541703954975222953277835579118533563155123/13434006243496357755671175858480750000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R4.24_q0_s0_none | -270153312500064383/16854000000000000 Ha/e | -1891073187500450681/8427000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R4.3871_q0_s0_none | -11438464164934185437408949011184242577431597/721748178980228800832466181061400000000000 Ha/e | -80069249154539298061862643078289698042021179/360874089490114400416233090530700000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R4.5419_q0_s0_none | -6061554760666600060280957336178161004457951/386797086368366329073881373569200000000000 Ha/e | -42430883324666200421966701353247127031205657/193398543184183164536940686784600000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R4.6968_q0_s0_none | -1641136116545353038447450572326101948341071/105886501560874107671175858480750000000000 Ha/e | -11487952815817471269132154006282713638387497/52943250780437053835587929240375000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R4.8516_q0_s0_none | -135400959937584778580489073877947953214252109/8826805411030175255775234131113500000000000 Ha/e | -947806719563093450063423517145635672499764763/4413402705515087627887617065556750000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R5.0065_q0_s0_none | -3655493061394718450763787721059563012916099/240619754422476509369406867846000000000000 Ha/e | -25588451429763029155346514047416941090412693/120309877211238254684703433923000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R5.12_q0_s0_none | -49447766666669/3276800000000 Ha/e | -346134366666683/1638400000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R5.1613_q0_s0_none | -5133276925424989168083246618106143/340978147762747117086368366285120 Ha/e | -35932938477974924176582726326743001/170489073881373558543184183142560 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R5.3161_q0_s0_none | -1205255497745596820998959417299653370717699/80746365393191630575293592983500000000000 Ha/e | -1205255497745596820998959417299653370717699/5767597528085116469663828070250000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R5.471_q0_s0_none | -166195132674337545413215400626062918222223313/11224308012486993245369406867846000000000000 Ha/e | -1163365928720362817892507804382440427555563191/5612154006243496622684703433923000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R5.6258_q0_s0_none | -40588804238019289188141140854613545160661113/2762155481978998435901996026866000000000000 Ha/e | -284121629666135024316987985982294816124627791/1381077740989499217950998013433000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R5.7806_q0_s0_none | -731277762747257691140582726341290666052207987/50123787721123836616857440166493500000000000 Ha/e | -5118944339230803837984079084389034662365455909/25061893860561918308428720083246750000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R5.9355_q0_s0_none | -36464457162683089039542143600524456900646971/2516426341608443640255686041326000000000000 Ha/e | -36464457162683089039542143600524456900646971/179744738686317402875406145809000000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R6.0903_q0_s0_none | -534031723898763037602705515085513501379543731/37092029136316333612486992715921000000000000 Ha/e | -3738222067291341263218938605598594509656806117/18546014568158166806243496357960500000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R6.2452_q0_s0_none | -6697277752341650137516337148870135207438769021/468024474505723333121331945889707000000000000 Ha/e | -46880944266391550962614360042090946452071383147/234012237252861666560665972944853500000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R6.4_q0_s0_none | -218522500000007/15360000000000 Ha/e | -1529657500000049/7680000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/N2-R6_q0_s0_none | -390180000000077/27000000000000 Ha/e | -2731260000000539/13500000000000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |
| Molecule/O2-R2.28241_q0_s2_none | -21275573736735885052433205519186350849731991/854667221950885706934812698669406250000000 Ha/e | -21275573736735885052433205519186350849731991/53416701371930356683425793666837890625000 | MOLECULE-IMS-LOCAL | ready, original exact geometry-resolved continuum proof |

### Interacting regional molecular IMS continuum bounds (2026-12-25 UTC)

Retain each localized group’s electron-electron interaction using exact certified radial orbital floors; discard only positive cross-region pairs. Minimize all spin occupations; independent replay verified 92 atomic spectral tables (910 exact determinant checks) and 194 molecular totals from 254 official inputs. [Proof and replay](https://github.com/jjoshua2/open-problems/tree/38c08dd304d04ae1fbcd85e2cd4bf9da1f49eddd/research/certified-molecule-ims-interacting). Values Ha/electron and total Ha.

| QMBL instance | Certified physical lower E/electron | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Molecule/AlH-R3.11389_q0_s0_none | -329279644383043550687742268890038412057615241/13574841478424627758824521515273400000000000 Ha/e | -329279644383043550687742268890038412057615241/969631534173187697058894393948100000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/B2-R3.00504_q0_s2_none | -2279108131057211204706161023148253988533157199/205438877424185663876003888388476590000000000 Ha/e | -2279108131057211204706161023148253988533157199/20543887742418566387600388838847659000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/Be2-R4.64873_q0_s0_none | -19589338557697153207263780528847443636023323/2836398586900815669137554894854900000000000 Ha/e | -19589338557697153207263780528847443636023323/354549823362601958642194361856862500000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/BeO-R2.115_q0_s0_none | -9200912566766829059/516657487500000000 Ha/e | -9200912566766829059/43054790625000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/BeO-R2.215_q0_s0_none | -97942031795584220221/5666689875000000000 Ha/e | -97942031795584220221/472224156250000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/BeO-R2.315_q0_s0_none | -26016874274504599867/1547476218750000000 Ha/e | -26016874274504599867/128956351562500000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/BeO-R2.415_q0_s0_none | -27596380393734539789/1684054968750000000 Ha/e | -27596380393734539789/140337914062500000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/BeO-R2.515_q0_s0_none | -70177377382110516983/4383380925000000000 Ha/e | -70177377382110516983/365281743750000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/BeO-R2.615_q0_s0_none | -4522293489358615653/288915006250000000 Ha/e | -13566880468075846959/72228751562500000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/BeO-R2.715_q0_s0_none | -28631869557023965937/1868605537500000000 Ha/e | -28631869557023965937/155717128125000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/BeO-R2.815_q0_s0_none | -3142941788077723079/209249066406250000 Ha/e | -9428825364233169237/52312266601562500 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/BeO-R2.915_q0_s0_none | -317662302102566842919/21540465375000000000 Ha/e | -317662302102566842919/1795038781250000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/BeO-R3.015_q0_s0_none | -16704699976199079983/1152186018750000000 Ha/e | -16704699976199079983/96015501562500000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/BeO-R3.115_q0_s0_none | -117020539057440666827/8199225125000000000 Ha/e | -351061617172322000481/2049806281250000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/BeO-R3.215_q0_s0_none | -7087027173211725971/503890968750000000 Ha/e | -7087027173211725971/41990914062500000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/BeO-R3.315_q0_s0_none | -22275514657803245023/1607174156250000000 Ha/e | -22275514657803245023/133931179687500000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/BeO-R3.415_q0_s0_none | -93260058643390468643/6822401625000000000 Ha/e | -93260058643390468643/568533468750000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/BeO-R3.515_q0_s2_none | -10838712433175294457/803089625000000000 Ha/e | -32516137299525883371/200772406250000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/BeO-R4.015_q0_s0_none | -365876611110035424797/28605339262500000000 Ha/e | -365876611110035424797/2383778271875000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/BeO-R4.015_q0_s2_none | -365876611110035424797/28605339262500000000 Ha/e | -365876611110035424797/2383778271875000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/BeO-R4.515_q0_s2_none | -1456081051166047151/118913812500000000 Ha/e | -1456081051166047151/9909484375000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/BeO-R5.015_q0_s2_none | -472995860158279482529/39941701078125000000 Ha/e | -472995860158279482529/3328475089843750000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/BeO-R5.515_q0_s2_none | -1484227779582613459483/128808477875000000000 Ha/e | -4452683338747840378449/32202119468750000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/BeO-R6.015_q0_s2_none | -2404802841480050715881/213418102218750000000 Ha/e | -2404802841480050715881/17784841851562500000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/BeO-R6.515_q0_s2_none | -11070502156747764431639/1001495083875000000000 Ha/e | -11070502156747764431639/83457923656250000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/BeO-R7.015_q0_s2_none | -6317009819168704484963/580557629437500000000 Ha/e | -6317009819168704484963/48379802453125000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/BeO-R7.515_q0_s2_none | -73351364854629443819/6833502225000000000 Ha/e | -73351364854629443819/569458518750000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/BeO-R8.015_q0_s2_none | -225866697728333328193/21295634587500000000 Ha/e | -225866697728333328193/1774636215625000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/BeO-R8.515_q0_s2_none | -157642019912836421741/15022176304687500000 Ha/e | -157642019912836421741/1251848025390625000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/BeO-R9.015_q0_s2_none | -466794545875449044899/44901799312500000000 Ha/e | -466794545875449044899/3741816609375000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2-R2.11574_q0_s0_none | -2293622916964129466616639094597425002308830607/135782453317110813028321822068753000000000000 Ha/e | -2293622916964129466616639094597425002308830607/11315204443092567752360151839062750000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2-R2.11574_q0_s2_none | -2293622916964129466616639094597425002308830607/135782453317110813028321822068753000000000000 Ha/e | -2293622916964129466616639094597425002308830607/11315204443092567752360151839062750000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2-R2.11725_q0_s0_none | -688726677142335727633829855298008458994669810331/40792970063461577882551372929843019000000000000 Ha/e | -2066180031427007182901489565894025376984009430993/10198242515865394470637843232460754750000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2-R2.11725_q0_s2_none | -688726677142335727633829855298008458994669810331/40792970063461577882551372929843019000000000000 Ha/e | -2066180031427007182901489565894025376984009430993/10198242515865394470637843232460754750000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2-R2.23328_q0_s0_none | -230856781634312715530845517022768058395957/14183294458182005445440972218409375000000 Ha/e | -692570344902938146592536551068304175187871/3545823614545501361360243054602343750000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2-R2.23328_q0_s2_none | -230856781634312715530845517022768058395957/14183294458182005445440972218409375000000 Ha/e | -692570344902938146592536551068304175187871/3545823614545501361360243054602343750000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2-R2.23422_q0_s0_none | -5133030320390123364335770509455244402894014507/315451076239561547674599718374139000000000000 Ha/e | -15399090961170370093007311528365733208682043521/78862769059890386918649929593534750000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2-R2.23422_q0_s2_none | -5133030320390123364335770509455244402894014507/315451076239561547674599718374139000000000000 Ha/e | -15399090961170370093007311528365733208682043521/78862769059890386918649929593534750000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2-R2.34804_q0_s0_none | -1974946677751330634614245675745171501656130569/125427539132810635648504725836779000000000000 Ha/e | -5924840033253991903842737027235514504968391707/31356884783202658912126181459194750000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2-R2.34912_q0_s0_none | -179000882923127758509875735543201696695276919/11371616227154942790126722312799750000000000 Ha/e | -179000882923127758509875735543201696695276919/947634685596245232510560192733312500000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2-R2.34912_q0_s2_none | -179000882923127758509875735543201696695276919/11371616227154942790126722312799750000000000 Ha/e | -179000882923127758509875735543201696695276919/947634685596245232510560192733312500000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2-R2.35082_q0_s0_none | -49452542461914059927617029406638864910154541987/3143112345303491131457496151932668687500000000 Ha/e | -148357627385742179782851088219916594730463625961/785778086325872782864374037983167171875000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2-R2.35082_q0_s2_none | -49452542461914059927617029406638864910154541987/3143112345303491131457496151932668687500000000 Ha/e | -148357627385742179782851088219916594730463625961/785778086325872782864374037983167171875000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2-R2.46836_q0_s2_none | -7155213166566311198219726668629733476017453/469256850927732329317943289279065625000000 Ha/e | -7155213166566311198219726668629733476017453/39104737577311027443161940773255468750000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2-R2.46874_q0_s2_none | -439707527568438624017580414313104883104944877/28839970609615452336593803837656988000000000 Ha/e | -1319122582705315872052741242939314649314834631/7209992652403863084148450959414247000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2-R2.5859_q0_s2_none | -3346192542055777501798397334148267901426014161/226016718590280866689853714903361800000000000 Ha/e | -10038577626167332505395192002444803704278042483/56504179647570216672463428725840450000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2-R2.58609_q0_s2_none | -2342570558453131887236841642821774118391691933007/158234827462760211823594618810738921400000000000 Ha/e | -7027711675359395661710524928465322355175075799021/39558706865690052955898654702684730350000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2-R2.82098_q0_s2_none | -206658262073062335611523933310532119887510573/14709765776020338078068197390781575000000000 Ha/e | -619974786219187006834571799931596359662531719/3677441444005084519517049347695393750000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2-R2.82193_q0_s2_none | -44108031004651824842302782804007419455894523751/3140185863475725362491847197987989000000000000 Ha/e | -44108031004651824842302782804007419455894523751/261682155289643780207653933165665750000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2-R3.05474_q0_s2_none | -28959276969581969024710226766033400678483589253/2156075355958694839077771400409871500000000000 Ha/e | -86877830908745907074130680298100202035450767759/539018838989673709769442850102467875000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2-R3.05607_q0_s2_none | -12363732961005972482439651308051229608407791499/920722376350902843515657533105341000000000000 Ha/e | -12363732961005972482439651308051229608407791499/76726864695908570292971461092111750000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2-R3.29115_q0_s0_none | -36669924418641482449529329913037516053005019/2843307783136080551565412473594262500000000 Ha/e | -36669924418641482449529329913037516053005019/236942315261340045963784372799521875000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2-R3.29115_q0_s2_none | -229187027616509306924210967199391047065989099/17770673644600509926729520715533262500000000 Ha/e | -229187027616509306924210967199391047065989099/1480889470383375827227460059627771875000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2-R3.29379_q0_s2_none | -2937062850820929629749701965783756839413866833/227830468386157385822482002539589000000000000 Ha/e | -2937062850820929629749701965783756839413866833/18985872365513115485206833544965750000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2-R3.52453_q0_s2_none | -1623946959209784106516534518193058903495917721/130434139466719424929879252388194500000000000 Ha/e | -1623946959209784106516534518193058903495917721/10869511622226618744156604365682875000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2-R3.52623_q0_s0_none | -10157018567728637406756549549030598290582249959/816000320415329729190564818480132156250000000 Ha/e | -10157018567728637406756549549030598290582249959/68000026701277477432547068206677679687500000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2-R3.52623_q0_s2_none | -10157018567728637406756549549030598290582249959/816000320415329729190564818480132156250000000 Ha/e | -10157018567728637406756549549030598290582249959/68000026701277477432547068206677679687500000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H2O2-quest_q0_s0_none | -57735743883040220359088816461227190222551508438353767901415152150025767583288170517/1562163897903018404338359948561804717799737277516129540274391073355797500000000000 Ha/e | -57735743883040220359088816461227190222551508438353767901415152150025767583288170517/52072129930100613477945331618726823926657909250537651342479702445193250000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H4-g1e449c_q0_s0_none | -15714701441702031706920194081997640787468628824856781453188041/834545961317425562196851309597501294724271403188000000000000 Ha/e | -15714701441702031706920194081997640787468628824856781453188041/52159122582339097637303206849843830920266962699250000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H4-g23ad13_q0_s0_none | -785704710395533147242971958496855307578636495599834316000231/41727298065871278109842565479875064736213570159400000000000 Ha/e | -785704710395533147242971958496855307578636495599834316000231/2607956129116954881865160342492191546013348134962500000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H4-g3fefc6_q0_s0_augccpcv5z | -92460474786001614205706605229/4883745121412157000000000000 Ha/e | -92460474786001614205706605229/305234070088259812500000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H4-g3fefc6_q0_s0_augccpcvqz | -92460474786001614205706605229/4883745121412157000000000000 Ha/e | -92460474786001614205706605229/305234070088259812500000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H4-g3fefc6_q0_s0_none | -92460474786001614205706605229/4883745121412157000000000000 Ha/e | -92460474786001614205706605229/305234070088259812500000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H4-g46673b_q0_s0_none | -15714241305967194898114582219512867990958187665819895696198851/834545961317425562196851309597501294724271403188000000000000 Ha/e | -15714241305967194898114582219512867990958187665819895696198851/52159122582339097637303206849843830920266962699250000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H4-g8ec7c6_q0_s0_none | -31428851034199920176299459646085817765126549277025976296500659/1669091922634851124393702619195002589448542806376000000000000 Ha/e | -31428851034199920176299459646085817765126549277025976296500659/104318245164678195274606413699687661840533925398500000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H4-g9284b5_q0_s0_none | -15714606461323069198307029422199248267510381414723185969722151/834545961317425562196851309597501294724271403188000000000000 Ha/e | -15714606461323069198307029422199248267510381414723185969722151/52159122582339097637303206849843830920266962699250000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H4-gb537ba_q0_s0_none | -6285641729831105668796880285414368238402809385609830455886117/333818384526970224878740523839000517889708561275200000000000 Ha/e | -6285641729831105668796880285414368238402809385609830455886117/20863649032935639054921282739937532368106785079700000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H4-gc2381d_q0_s0_none | -15714053726575321402664968096322735820486869824429738197983627/834545961317425562196851309597501294724271403188000000000000 Ha/e | -15714053726575321402664968096322735820486869824429738197983627/52159122582339097637303206849843830920266962699250000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H4-gf241c7_q0_s0_none | -6285905183401967753573501225633306164283246807176182790395137/333818384526970224878740523839000517889708561275200000000000 Ha/e | -6285905183401967753573501225633306164283246807176182790395137/20863649032935639054921282739937532368106785079700000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H4-quest_q0_s0_none | -7362900402894885431160147479656897287611664577483296220081762339/388661848424360518813599894483944968838198874102860500000000000 Ha/e | -7362900402894885431160147479656897287611664577483296220081762339/24291365526522532425849993405246560552387429631428781250000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H4-w411_q0_s0_none | -4272111368810750393979086858328529552645174444968794982524844326210557997843218749/225546705816610508113759138443297596929605288212902305360053934441784000000000000 Ha/e | -4272111368810750393979086858328529552645174444968794982524844326210557997843218749/14096669113538156757109946152706099808100330513306394085003370902611500000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H5-bh76c2h5_q0_s1_none | -9704960681008543436173473109697828107090421489/505034471462991309835976067195790500000000000 Ha/e | -9704960681008543436173473109697828107090421489/29707910086058312343292709835046500000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H5-bh76c2h5ts_q0_s1_none | -4976726507106383868214221943871162727330791848991425376549/244607830044099505465592853653835217771164577800000000000 Ha/e | -4976726507106383868214221943871162727330791848991425376549/14388695884947029733270167861990306927715563400000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H6-bbmep00_q0_s0_none | -8241650599057275897526361296632143420342711124794771290481756233757401322547896524319902219/406202390536270716774793954938557644670816618541658305337419852697315175367171843750000000 Ha/e | -8241650599057275897526361296632143420342711124794771290481756233757401322547896524319902219/22566799474237262043044108607697646926156478807869905852078880705406398631509546875000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H6-bbmep01_q0_s0_none | -3206561038241864326549919339599680178668887593180270207747548888515636522194236311223987283669636554019765791116851437844454261003977257916583146460227/158563267991912758820682278581113286897639547210479978372768059048946406463129665233080530759407725310865636367990103449284008275058191966000000000000 Ha/e | -9619683114725592979649758018799040536006662779540810623242646665546909566582708933671961851008909662059297373350554313533362783011931773749749439380681/26427211331985459803447046430185547816273257868413329728794676508157734410521610872180088459901287551810939394665017241547334712509698661000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H6-bbmep02_q0_s0_none | -8906854514809762192924845009200934192315200843367984518713087245218660175350429311803622620958556903039134994929995537033543213743589099939869029699/441496970156309876082727545577987576289176882655358397917082262907520364510187014847549407469159827144656286468817748237159642720695282000000000000 Ha/e | -8906854514809762192924845009200934192315200843367984518713087245218660175350429311803622620958556903039134994929995537033543213743589099939869029699/24527609453128326449040419198777087571620937925297688773171236828195575806121500824863855970508879285814238137156541568731091262260849000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H6-bbmep03_q0_s0_none | -30216300511258803978112222512629508200575025223573880558885427199342070694139108562085701615816106091380402171994104358161814443007346550659991/1492269419407458192238980298791015217269387269311914554901944453212273631779448058908610548741193513198491306708463603172342957504875000000000 Ha/e | -30216300511258803978112222512629508200575025223573880558885427199342070694139108562085701615816106091380402171994104358161814443007346550659991/82903856633747677346610016599500845403854848295106364161219136289570757321080447717145030485621861844360628150470200176241275416937500000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H6-bbmep04_q0_s0_none | -4785511926284621879528346626025702742640859431100583851785608247379084750224073472616824022269773044126212413452598988371724180728687643/233587445342765779667568094562039204653267057109056527388220533799775009521526557777781546392492880843544419137399962040727750000000000 Ha/e | -4785511926284621879528346626025702742640859431100583851785608247379084750224073472616824022269773044126212413452598988371724180728687643/12977080296820321092642671920113289147403725394947584854901140766654167195640364320987863688471826713530245507633331224484875000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H6-bbmep05_q0_s0_none | -9610629385260162957476083926847835671308457735565889926709013639839591788422937491321822388326939340687541282108886036625129622119861530918607027626309/456790715859070918448422091016819984815089482040642723934049267041640176381034508256659486454197491360655678655214160631869552950417385338000000000000 Ha/e | -9610629385260162957476083926847835671308457735565889926709013639839591788422937491321822388326939340687541282108886036625129622119861530918607027626309/25377261992170606580467893945378888045282749002257929107447181502313343132279694903147749247455416186703093258623008923992752941689854741000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H6-bbmep06_q0_s0_none | -419398307703682969013237849285715677981393899789630280678528729090370900785259357884690137532084650305907279015116452828707308355590343328545851214643/19785979182748317912713921577630022267690765067816617368313475616966739506169978226218904376688216101533005260042737140465011966140164240500000000000 Ha/e | -1258194923111048907039713547857147033944181699368890842035586187271112702355778073654070412596253950917721837045349358486121925066771029985637553643929/3297663197124719652118986929605003711281794177969436228052245936161123251028329704369817396114702683588834210007122856744168661023360706750000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H6-bbmep07_q0_s0_none | -4113446782744273556173440163285056732689893824496067924566178410489883118366561962697987394004009247981753473355409185469779869207285573194682809/188562341319247039631036098023689019110819909031355104616135696940509889707292025714783209478914078726602008956019212630895356843398000000000000 Ha/e | -37021021044698462005560961469565510594209044420464611321095605694408948065299057664281886546036083231835781260198682669228018822865570158752145281/94281170659623519815518049011844509555409954515677552308067848470254944853646012857391604739457039363301004478009606315447678421699000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H6-bbmep08_q0_s0_none | -28707882524720903334831526298880904721493711294785684869294300746359146068003052080452909334630377834691179445877244054100009870856393915492143814633/1277730325626079828293904531314070878919175022885154646850187543100692488986032698272725998677312303033564706704122442459822562479891499600000000000 Ha/e | -86123647574162710004494578896642714164481133884357054607882902239077438204009156241358728003891133504073538337631732162300029612569181746476431443899/212955054271013304715650755219011813153195837147525774475031257183448748164338783045454333112885383838927451117353740409970427079981916600000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H6-bbmep09_q0_s0_none | -101353213258215983585472058815927623475832062776783098620935249321497922190649490012676725386278425732952918556082418494894924438709059144356311242991637/4654971907931863454640840395612384174068665943210941005348429669886974916990097382086494516459476250708854069525116429851357055803772962258000000000000 Ha/e | -304059639774647950756416176447782870427496188330349295862805747964493766571948470038030176158835277198858755668247255484684773316127177433068933728974911/775828651321977242440140065935397362344777657201823500891404944981162486165016230347749086076579375118142344920852738308559509300628827043000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H6-bbmep10_q0_s0_none | -96900954358447870831353855694911473832342413431593134752948624997261954703965234663791322738950702059568725641466498213646303396475516695595860903/4468563026787562998122387804350556067922947908521985302839759287533977572850334978278079864188158845079542209962191916014485972520016550000000000 Ha/e | -290702863075343612494061567084734421497027240294779404258845874991785864111895703991373968216852106178706176924399494640938910189426550086787582709/744760504464593833020397967391759344653824651420330883806626547922329595475055829713013310698026474179923701660365319335747662086669425000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H6-bbmep11_q0_s0_none | -2392725888037608863217837621695598637454995735527685318437574185718583662781044067283871809658053206500650929705640306424652774957709242797/110313370486670539978648584795293029302900322911490312237621944022168546611971765816763589589686702422307491614355845832205014000000000000 Ha/e | -2392725888037608863217837621695598637454995735527685318437574185718583662781044067283871809658053206500650929705640306424652774957709242797/6128520582592807776591588044182946072383351272860572902090108001231585922887320323153532754982594579017082867464213657344723000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H6-bbmep12_q0_s0_none | -430939540878224041259647308326710839056745696186374612884952417098243230405887144576241058143719189248231807923505815473375127892505622101412487267/19990054653491363943983741357067647631903627533376665431671095832488266464191448156242513427582559895671227321204253483706331965583462000000000000 Ha/e | -430939540878224041259647308326710839056745696186374612884952417098243230405887144576241058143719189248231807923505815473375127892505622101412487267/1110558591860631330221318964281535979550201529632036968426171990693792581343969342013472968199031105315068184511347415761462886976859000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H6-bbmep13_q0_s0_none | -521162748927800587102529552671742260913443225995331493404504940512233632138128131226483841344422223084903952988046717203000921879895958433144629/24293423985715973075229374127782992188198525551510678224211806713759015333907708776443836678749045853118757292528838823983866356681000000000000 Ha/e | -521162748927800587102529552671742260913443225995331493404504940512233632138128131226483841344422223084903952988046717203000921879895958433144629/1349634665873109615290520784876832899344362530639482123567322595208834185217094932024657593263835880728819849584935490221325908704500000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H6-bbmep14_q0_s0_none | -9299431125085365176268953148229501401781430416252334346024279725513892899536207664586690486357120355229247769131455784652184132937596986630944981913537/435495710937607701489511454865769349027357330111616010144923808774183540680038013910319451688495146910169968132118808410213945867984476363677312000000 Ha/e | -9299431125085365176268953148229501401781430416252334346024279725513892899536207664586690486357120355229247769131455784652184132937596986630944981913537/24194206163200427860528414159209408279297629450645333896940211598565752260002111883906636204916397050564998229562156022789663659332470909093184000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H6-bbmep15_q0_s0_none | -11596880421346506164832113204916911325749297099121171807013512831167227755419847989632504163359062438762068995056654247548166524284833964039/545460492539504453552475261020445049575733072603768620055556664098139365408092413536814751154018842558944244058676071258921046000000000000 Ha/e | -11596880421346506164832113204916911325749297099121171807013512831167227755419847989632504163359062438762068995056654247548166524284833964039/30303360696639136308470847834469169420874059589098256669753148005452186967116245196489708397445491253274680225482003958828947000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H6-bbmep16_q0_s0_none | -174421110807831152190043812734185880693270721947204735163671804868754532347005290865142185191668047188616981642305245236069872139324845624985620983821302426653/8226196498478755307857484544099461547774238236125817244178879276062182364564777304503343055292636406504111879852344596081559065026652391311724314000000000000 Ha/e | -174421110807831152190043812734185880693270721947204735163671804868754532347005290865142185191668047188616981642305245236069872139324845624985620983821302426653/457010916582153072658749141338858974876346568673656513565493293114565686920265405805741280849590911472450659991796922004531059168147355072873573000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H6-bbmep17_q0_s0_none | -72887871425015062407294339102931605337696729056776003117611548105795700218053564292142676726502150307287876767536366003826162125362294794097873052920348661/3444857610951961767312440030771490977333929378876209733212796307007983013311034102777404381241581258964789727086056457987622357574733295273578000000000000 Ha/e | -72887871425015062407294339102931605337696729056776003117611548105795700218053564292142676726502150307287876767536366003826162125362294794097873052920348661/191380978386220098184024446153971720962996076604233874067377572611554611850613005709855798957865625498043873727003136554867908754151849737421000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H6-bbmep18_q0_s0_none | -11057024061083776095011092289659796507063580490288073466723042671312955976129819206723446280148049334648534729677332719374563587009299095238567062133756231/523547166020760817327354991855400241480139331285234577559602127620089019050348166766154577303279590957074872018953058091781891684937468915088400000000000 Ha/e | -11057024061083776095011092289659796507063580490288073466723042671312955976129819206723446280148049334648534729677332719374563587009299095238567062133756231/29085953667820045407075277325300013415563296182513032086644562645560501058352675931453032072404421719837492889941836560654549538052081606393800000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H6-bbmep19_q0_s0_none | -2315494718960417483899902279881233081357678291098630998647586507477972253649661168335228681208365159690300975310152202450027805379053680461588996778564511946811/109807971317948829759527391165492270126483587549498460146935959837029598193043468032040751917272720428031786049217122890235966319266478243241197363000000000000 Ha/e | -2315494718960417483899902279881233081357678291098630998647586507477972253649661168335228681208365159690300975310152202450027805379053680461588996778564511946811/6100442850997157208862632842527348340360199308305470008163108879834977677391303779557819550959595579335099224956506827235331462181471013513399853500000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H7N-bh76rkt19_q0_s2_none | -74479510601780498050133746008235968846797818090523135352636927279709753380940871/2331068557627537292761215789082652344805181382039893474742184283523875000000000 Ha/e | -74479510601780498050133746008235968846797818090523135352636927279709753380940871/89656482985674511260046761118563551723276207001534364413160933981687500000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C2H8-s22n8_q0_s0_none | -429620046781219596419317164386970174610552686951469512508719001778319/24319568744010292269765207308308310247126089347519635835000000000000 Ha/e | -429620046781219596419317164386970174610552686951469512508719001778319/1215978437200514613488260365415415512356304467375981791750000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C4H6-g7e886a_q0_s0_augccpcvqz | -35382708026933032021804128555886685823976606579/839765528197189789847848592690385000000000000 Ha/e | -35382708026933032021804128555886685823976606579/27992184273239659661594953089679500000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C4H6-g7e886a_q0_s0_none | -35382708026933032021804128555886685823976606579/839765528197189789847848592690385000000000000 Ha/e | -35382708026933032021804128555886685823976606579/27992184273239659661594953089679500000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C4H6-quest_q0_s0_none | -416301903791728236890583948695723509432062903153172929579814817428511053392941573639560041613755404424808388827134584063/11119300908356165935955650927428116871096883535006847736361153017012238767775665387555017854356159337384295000000000000 Ha/e | -416301903791728236890583948695723509432062903153172929579814817428511053392941573639560041613755404424808388827134584063/370643363611872197865188364247603895703229451166894924545371767233741292259188846251833928478538644579476500000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/C4H6-s22n16_q0_s0_none | -2960639029515364353546808748109633641469766641428050372933126689019561833972602272331543816689834998139393/97527573280752638013970251222637653454240890234176218500843596684616213457081533516877125210000000000000 Ha/e | -2960639029515364353546808748109633641469766641428050372933126689019561833972602272331543816689834998139393/3250919109358421267132341707421255115141363007805873950028119889487207115236051117229237507000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CH2O-quest_q0_s0_none | -64662774089869818911279772654165162100299891659524183818924293/3079366453090714918035232933165729432489771001232000000000000 Ha/e | -64662774089869818911279772654165162100299891659524183818924293/192460403318169682377202058322858089530610687577000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CH3F2-bh76fch3fcomp_q-1_s0_none | -165978715115362228691708072736853541903439139194110281627088915568615209/5231794398686456794845865316690992127111921958655973333389800000000000 Ha/e | -165978715115362228691708072736853541903439139194110281627088915568615209/186849799953087742673066618453249718825425784237713333335350000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CH3F2-bh76fch3fts_q-1_s0_none | -6146619561660859912004240503157505776581135086410441619633129647246324129189574801/180986214883610495883030229933605796652577935586213929902642594733572000000000000 Ha/e | -6146619561660859912004240503157505776581135086410441619633129647246324129189574801/6463793388700374852965365354771635594734926270936211782237235526199000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CH3NO-bbmep00_q0_s0_none | -297973927676339613045193666153171441588199898790853424313766237403916419764786587940141093858276042272797037/9348969700122318903636504002725994060232933368138206386667732400429988278625749421641314012644000000000000 Ha/e | -297973927676339613045193666153171441588199898790853424313766237403916419764786587940141093858276042272797037/389540404171763287651521000113583085843038890339091932777822183351249511609406225901721417193500000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CH3NO-bbmep01_q0_s0_none | -9964276124885082596364504785853147052603547472026532151764488913277966058141773024699584959498218139096119173018397975063/316878535910825822393254542722739451882377283632625236670732809054967060653658128216112520810813556289172392000000000000 Ha/e | -29892828374655247789093514357559441157810642416079596455293466739833898174425319074098754878494654417288357519055193925189/39609816988853227799156817840342431485297160454078154583841601131870882581707266027014065101351694536146549000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CH3NO-bbmep02_q0_s0_none | -67483187746719457006082736826378952747270443863905420576816675085044652898222451182286389546569549969561919138759479980215051/2180258152703410886256768749217132955255526662218628587581693555170112378330916342066013882237284460219858608084000000000000 Ha/e | -67483187746719457006082736826378952747270443863905420576816675085044652898222451182286389546569549969561919138759479980215051/90844089695975453594032031217380539802313610925776191149237231465421349097121514252750578426553519175827442003500000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CH3NO-bbmep03_q0_s0_none | -2586703758109200804503477959976279618136958362117578205995426577428057228238674288086550191521456448257010107408076118903/84504152366686747390766424861588018893069322553943091699030049504426552963765239622469523586821625627794276000000000000 Ha/e | -2586703758109200804503477959976279618136958362117578205995426577428057228238674288086550191521456448257010107408076118903/3521006348611947807948601035899500787211221773080962154126252062684439706823551650936230149450901067824761500000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CH3NO-bbmep04_q0_s0_none | -127594944087130139053191493241092013386976522138815292658359593321461362986029031312508895884723788351133639/4191752621186183579257902701455404452522903378969222246209540291877869424190019810626163724572080000000000 Ha/e | -127594944087130139053191493241092013386976522138815292658359593321461362986029031312508895884723788351133639/174656359216090982469079279227308518855120974123717593592064178828244559341250825442756821857170000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CH3NO-bbmep05_q0_s0_none | -80594279712958431875954278688773509792291367598964097570054385555507014238020395051069760684413779668877932821468164867/2607418623125150064872468286410185444231795578759689779598512263733990168941949967733343070093633519724852000000000000 Ha/e | -80594279712958431875954278688773509792291367598964097570054385555507014238020395051069760684413779668877932821468164867/108642442630214586036352845267091060176324815781653740816604677655582923705914581988889294587234729988535500000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CH3NO-bbmep06_q0_s0_none | -3706072642449688535840291097488371772400264725524985730500687529466389875562860256914957101840354888088709846670831/113693473248801541611680387420171972816955113990114192282361187890120403881537391838154864879933604584000000000000 Ha/e | -3706072642449688535840291097488371772400264725524985730500687529466389875562860256914957101840354888088709846670831/4737228052033397567153349475840498867373129749588091345098382828755016828397391326589786036663900191000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CH3NO-bbmep07_q0_s0_none | -573615427558819031671631317073729219744853561926086041395973337689859616847065657435333783086951629638578268874715075430954917/16592359769599908426716927246037503443792204506641914715063755036766331374293182464769538453229592810913234396623000000000000 Ha/e | -573615427558819031671631317073729219744853561926086041395973337689859616847065657435333783086951629638578268874715075430954917/691348323733329517779871968584895976824675187776746446460989793198597140595549269365397435551233033788051433192625000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CH3NO-bbmep08_q0_s0_none | -53266637492265279501128755815820016442018754984188014272952210112278136298618207354788057289807213910570519976007706810576939/1539081430967917780598954985715802887845432861666150353715478481859964427039679343517019208747667123192310194904000000000000 Ha/e | -53266637492265279501128755815820016442018754984188014272952210112278136298618207354788057289807213910570519976007706810576939/64128392956996574191623124404825120326893035902756264738144936744165184459986639313209133697819463466346258121000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CH3NO-bbmep09_q0_s0_none | -631888480871849082124601847981680237466773261367961453450635963960967183557969060580160472341156869958797893217450416187467877/18356817752858824213324798317240764262400116989217197174831543822953496345715097442972979646200240136848694963512000000000000 Ha/e | -631888480871849082124601847981680237466773261367961453450635963960967183557969060580160472341156869958797893217450416187467877/764867406369117675555199929885031844266671541217383215617980992623062347738129060123874151925010005702028956813000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CH3NO-bbmep10_q0_s0_none | -2241383606007374751843866791977308787097927927806254032045624815267763581128534167129460969737821962945608045186857915536918281/65249016444701175542250979456152455627815311549091921113367286895416925498528715250257457988749334540611449400487000000000000 Ha/e | -2241383606007374751843866791977308787097927927806254032045624815267763581128534167129460969737821962945608045186857915536918281/2718709018529215647593790810673018984492304647878830046390303620642371895772029802094060749531222272525477058353625000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CH3NO-bbmep11_q0_s0_none | -117588376381320250247714972956904169177036858966461472387903842164218895109384724059304594428435190671664270642210486896670643279/3452049964052495906201127896785390226379495220783725268809909739706405771705954903797315110736784051653222780871892000000000000 Ha/e | -117588376381320250247714972956904169177036858966461472387903842164218895109384724059304594428435190671664270642210486896670643279/143835415168853996091713662366057926099145634199321886200412905821100240487748120991554796280699335485550949202995500000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CH3NO-bbmep12_q0_s0_none | -11845997159831149578568605016799177937887851704098686944194654348159696596556575698084788220286526003445793162637843742522917/349627878398140232565120044502072488092215360525222212556798379448677935252612789010148017933226798714547901608000000000000 Ha/e | -11845997159831149578568605016799177937887851704098686944194654348159696596556575698084788220286526003445793162637843742522917/14567828266589176356880001854253020337175640021884258856533265810361580635525532875422834080551116613106162567000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CH3NO-bbmep13_q0_s0_none | -28259027264823911436720284665840858410240383494480886493154610343292455953838727980078899527951777510270005367845924639143442079/838934988775888298087456498243732728287016616164635192240523075046753792087669967995035399749909195851963978599492800000000000 Ha/e | -28259027264823911436720284665840858410240383494480886493154610343292455953838727980078899527951777510270005367845924639143442079/34955624532328679086977354093488863678625692340193133010021794793614741336986248666459808322912883160498499108312200000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CH3NO-bbmep14_q0_s0_none | -91932842322941398446674105869476575154112560832920536365751997982065891769387213339738709596595344944517625507518315410757859993/2734545894556147078217500407127229711191770704690346790694321366674316033753546221595690335537445515201707637167708000000000000 Ha/e | -91932842322941398446674105869476575154112560832920536365751997982065891769387213339738709596595344944517625507518315410757859993/113939412273172794925729183630301237966323779362097782945596723611429834739731092566487097314060229800071151548654500000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CH3NO-bbmep15_q0_s0_none | -322359344105551285674923183249051800438816966001640493042917959212149284295263362017450451393127876805490948125714855301316877454381/9602523038067952891484022289375470795449329841493318606394655689131636316546118968546583045255351320917228911423975448000000000000 Ha/e | -322359344105551285674923183249051800438816966001640493042917959212149284295263362017450451393127876805490948125714855301316877454381/400105126586164703811834262057311283143722076728888275266443987047151513189421623689440960218972971704884537975998977000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CH3NO-bbmep16_q0_s0_none | -62746773409280645536712113363539181090982082900571575586800147868024950272170056788105654052457393627015843228674061330891981/1888077069311318528563808391904584309609624600990221853407478112019387767697364670100984184952635516409265283048000000000000 Ha/e | -62746773409280645536712113363539181090982082900571575586800147868024950272170056788105654052457393627015843228674061330891981/78669877887971605356825349662691012900401025041259243891978254667474490320723527920874341039693146517052720127000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CH3NO-bbmep17_q0_s0_none | -1659604721502167775128586324962878750559299848578229927623628912238637415722292437551341458204368649397641316029100759712597/50983455550470074700475040744101512267572232269264586917910200353232961113612560187394729045562275475330562376000000000000 Ha/e | -1659604721502167775128586324962878750559299848578229927623628912238637415722292437551341458204368649397641316029100759712597/2124310647936253112519793364337563011148843011219357788246258348051373379733856674474780376898428144805440099000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CH3NO-bbmep18_q0_s0_none | -48891891480332572042470172042891019056578076517391397050174209314251253943056225928041348474037782433890514301539545007749/1516062675620511307354018654907227158745492059778911300898281207516552874824374640391001207095783040711299428000000000000 Ha/e | -48891891480332572042470172042891019056578076517391397050174209314251253943056225928041348474037782433890514301539545007749/63169278150854637806417443954467798281062169157454637537428383646523036451015610016291716962324293362970809500000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CH3NO-bbmep19_q0_s0_none | -22504834632009040792299711883205565858255900371208731004463542342959003052349130348522761522080271085115784080572932846201/703483023646244242205901389657884009910076523404225814608475112227423490939522007417706338997424387132145666000000000000 Ha/e | -22504834632009040792299711883205565858255900371208731004463542342959003052349130348522761522080271085115784080572932846201/29311792651926843425245891235745167079586521808509408942019796342809312122480083642404430791559349463839402750000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CH3NO-quest_q0_s0_none | -6559799676528196889057326749825472358127283332489375253348269178168357827744022688405540964607715060729861/218482592022296667602936570966066978833823987639059758257026243926045194768602224069413462856000000000000 Ha/e | -6559799676528196889057326749825472358127283332489375253348269178168357827744022688405540964607715060729861/9103441334262361150122357123586124118075999484960823260709426830251883115358426002892227619000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CH5N-bh76rkt18_q0_s2_none | -298042149871448219917344769618275895938140084273925067499912149213/15943375233825978977936765114958127336847300717501962000000000000 Ha/e | -2682379348843033979256102926564483063443260758465325607499209342917/7971687616912989488968382557479063668423650358750981000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CH5N-gbc120a_q0_s0_augccpcvqz | -563419002539753382855509413720603372335105684605323299213782091675609645432188829465656062938389/26851270195850221803619485785737500548403093942424619562336705586387910144079117834000000000000 Ha/e | -563419002539753382855509413720603372335105684605323299213782091675609645432188829465656062938389/1491737233102790100201082543652083363800171885690256642352039199243772785782173213000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CH5N-gbc120a_q0_s0_none | -563419002539753382855509413720603372335105684605323299213782091675609645432188829465656062938389/26851270195850221803619485785737500548403093942424619562336705586387910144079117834000000000000 Ha/e | -563419002539753382855509413720603372335105684605323299213782091675609645432188829465656062938389/1491737233102790100201082543652083363800171885690256642352039199243772785782173213000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CHF-quest_q0_s0_none | -772196307131552102955020795320749893956007640081025614990848229437/36584041892159517334870100326869507342988138790599378560000000000 Ha/e | -772196307131552102955020795320749893956007640081025614990848229437/2286502618259969833429381270429344208936758674412461160000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CHN-bh76hcn_q0_s0_none | -23052930311864518122785170388068987781/1223185978305779972393546000000000000 Ha/e | -23052930311864518122785170388068987781/87370427021841426599539000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CHN-bh76hcnts_q0_s0_none | -231010988350899935250197443856315153/11084545973133422250377000000000000 Ha/e | -231010988350899935250197443856315153/791753283795244446455500000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CHN-bh76hnc_q0_s0_none | -222125619906688641918478071341/11744089406898084600000000000 Ha/e | -222125619906688641918478071341/838863529064148900000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CLiN-licn0_q0_s0_none | -445077949933463808080764470451182722971409100785446972811784823/21041351987821154495642847380188865527128163024354000000000000 Ha/e | -445077949933463808080764470451182722971409100785446972811784823/1315084499238822155977677961261804095445510189022125000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CLiN-licn1_q0_s0_none | -32269806992845683673463766644420910395660742881040732033885099991471/1543119003120539401854650786630109568291059655327656378000000000000 Ha/e | -32269806992845683673463766644420910395660742881040732033885099991471/96444937695033712615915674164381848018191228457978523625000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CLiN-licn2_q0_s0_none | -4300456236293819233016573326367267097981200241272183934129501349/207816095517364458564674596380361762470264947230224000000000000 Ha/e | -4300456236293819233016573326367267097981200241272183934129501349/12988505969835278660292162273772610154391559201889000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CLiN-licn3_q0_s0_none | -16442131861453321027761771993304159836408503635393215264777707239/808044553534103267541684957979334757082371982140144000000000000 Ha/e | -16442131861453321027761771993304159836408503635393215264777707239/50502784595881454221355309873708422317648248883759000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CLiN-licn4_q0_s0_none | -717932930865117750541876732971345557901757512453070935376957/35779214177607622779716248079024490028621479204000000000000 Ha/e | -717932930865117750541876732971345557901757512453070935376957/2236200886100476423732265504939030626788842450250000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CO-R2.14209_q0_s0_none | -73865989871188834863554860779162566292218579679/3710712669490517269683870905607303062500000000 Ha/e | -73865989871188834863554860779162566292218579679/265050904963608376405990778971950218750000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CO-R2.173_q0_s0_augccpcv5z | -48198201632093716208631/2443893378062500000000 Ha/e | -48198201632093716208631/174563812718750000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CO-R2.173_q0_s0_augccpcvqz | -48198201632093716208631/2443893378062500000000 Ha/e | -48198201632093716208631/174563812718750000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/CO-R2.173_q0_s0_none | -48198201632093716208631/2443893378062500000000 Ha/e | -48198201632093716208631/174563812718750000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/F2-R2.66999_q0_s0_none | -5421603375800812042488790100221312068686918753/233915953992654688457995989772115250000000000 Ha/e | -16264810127402436127466370300663936206060756259/38985992332109114742999331628685875000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/H4O2-s22n2_q0_s0_none | -352646418267519289758064854397642781970930979530331006213946290309278084281680702404011/18102503254265334329331770399174126849795467553039418216468025913146107180000000000000 Ha/e | -352646418267519289758064854397642781970930979530331006213946290309278084281680702404011/905125162713266716466588519958706342489773377651970910823401295657305359000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/HN2O-bh76n2ohts_q0_s1_none | -73944977811472955840486114176871093397348911/2432107380959299924270337240611500000000000 Ha/e | -73944977811472955840486114176871093397348911/105743799172143474968275532200500000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/HN3-w411_q0_s0_none | -428123928308310292849418415320224115933129054706514393220422189510558730513410727423/14676531218450232179475588157476618347455297776631075609415487298463176500000000000 Ha/e | -428123928308310292849418415320224115933129054706514393220422189510558730513410727423/667115055384101462703435825339846288520695353483230709518885786293780750000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/HNO-quest_q0_s0_none | -49309697545516484549102307026050347392223075073669395089950150535051549/2240184271997745544912545575480907422663673387685182399504000000000000 Ha/e | -49309697545516484549102307026050347392223075073669395089950150535051549/140011516999859096557034098467556713916479586730323899969000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/HNa-R3.56667_q0_s0_none | -200522610724477545141545407232194689388873057/10685747838996144663916580106627360000000000 Ha/e | -200522610724477545141545407232194689388873057/890478986583012055326381675552280000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/Li2-R5.05086_q0_s0_none | -1959865789613794752868037742889974537994365499/404192862622836519984041699784438375000000000 Ha/e | -1959865789613794752868037742889974537994365499/67365477103806086664006949964073062500000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/Li2-R5.051_q0_s0_augccpcv5z | -878056601179755371115853/181088441898000000000000 Ha/e | -878056601179755371115853/30181406983000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/Li2-R5.051_q0_s0_augccpcvqz | -878056601179755371115853/181088441898000000000000 Ha/e | -878056601179755371115853/30181406983000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/Li2-R5.051_q0_s0_none | -878056601179755371115853/181088441898000000000000 Ha/e | -878056601179755371115853/30181406983000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R1.7548_q0_s0_none | -39601864400134868195842603787869610694728981149/1751442247658688955912591050988554750000000000 Ha/e | -39601864400134868195842603787869610694728981149/125103017689906353993756503642039625000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R1.9097_q0_s0_none | -176458366324605302193427691404595780936549031907/8296624349635795961698231009365244750000000000 Ha/e | -176458366324605302193427691404595780936549031907/592616024973985425835587929240374625000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R2.0645_q0_s0_none | -781990919409094412945263816857440445493/38786264308012484568574401664932400000 Ha/e | -781990919409094412945263816857440445493/2770447450572320326326742976066600000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R2.068_q0_s0_augccpcv5z | -6850961043735347753/340186000000000000 Ha/e | -6850961043735347753/24299000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R2.068_q0_s0_augccpcvqz | -6850961043735347753/340186000000000000 Ha/e | -6850961043735347753/24299000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R2.068_q0_s0_none | -6850961043735347753/340186000000000000 Ha/e | -6850961043735347753/24299000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R2.07927_q0_s0_none | -15789033121732147993622432743826754598027432577/786848799555939941373281296670102000000000000 Ha/e | -15789033121732147993622432743826754598027432577/56203485682567138669520092619293000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R2.2194_q0_s0_none | -15394682013108872608710826449444497901779457393/800399583766909743858480749219586500000000000 Ha/e | -107762774091762108260975785146111485312456201751/400199791883454871929240374609793250000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R2.3742_q0_s0_none | -109156662568778769951804662140825249011056801441/5918634755463058444720083246618138000000000000 Ha/e | -109156662568778769951804662140825249011056801441/422759625390218460337148803329867000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R2.48_q0_s0_none | -724227110840217833/40362000000000000 Ha/e | -724227110840217833/2883000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R2.529_q0_s0_none | -850446905560998145514344524464711823953011447/47970031217481800081581685744017200000000000 Ha/e | -850446905560998145514344524464711823953011447/3426430801248700005827263267429800000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R2.6839_q0_s0_none | -258849361795307439768320998294756923263830318231/15126643080124872363421436004162429000000000000 Ha/e | -258849361795307439768320998294756923263830318231/1080474505723205168815816857440173500000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R2.8387_q0_s0_none | -28048600985230743981958518210687243598705657/1692237252861602689698231009365250000000000 Ha/e | -28048600985230743981958518210687243598705657/120874089490114477835587929240375000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R2.9935_q0_s0_none | -1515175388639687966992768266349532344628542109/94093985431841819258272632674298000000000000 Ha/e | -1515175388639687966992768266349532344628542109/6720998959417272804162330905307000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R3.1484_q0_s0_none | -2550754417361469286793345140491211585723586087/162624349635796051117585848074922000000000000 Ha/e | -2550754417361469286793345140491211585723586087/11616024973985432222684703433923000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R3.3032_q0_s0_none | -1002487065529397070492163748489716043499462149/65467804370447454408324661810614000000000000 Ha/e | -1002487065529397070492163748489716043499462149/4676271740746246743451761557901000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R3.36_q0_s0_none | -80365219690010257/5292000000000000 Ha/e | -80365219690010257/378000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R3.4581_q0_s0_none | -6914647063731306209827312725567089310253513/461622084838097501034461651466000000000000 Ha/e | -6914647063731306209827312725567089310253513/32973006059864107216747260819000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R3.6129_q0_s0_none | -919669822668263360610243263257640453524262227/62654734651404782764620187304890800000000000 Ha/e | -919669822668263360610243263257640453524262227/4475338189386055911758584807492200000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R3.7677_q0_s0_none | -107366678596591112808141614402169578507102965291/7452836628511968015808532778355937250000000000 Ha/e | -107366678596591112808141614402169578507102965291/532345473465140572557752341311138375000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R3.9226_q0_s0_none | -114372575293543964688753023268692975225694503851/8077985431841832568208116545265389000000000000 Ha/e | -114372575293543964688753023268692975225694503851/576998959417273754872008324661813500000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R4.0774_q0_s0_none | -24321315389034585474046140271481629687493447/1745661602497398819396462018730500000000000 Ha/e | -24321315389034585474046140271481629687493447/124690114464099915671175858480750000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R4.2323_q0_s0_none | -2581373671029272836246666322571834429198155123/188076087408949008579396462018730500000000000 Ha/e | -2581373671029272836246666322571834429198155123/13434006243496357755671175858480750000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R4.24_q0_s0_none | -1618097207960450681/117978000000000000 Ha/e | -1618097207960450681/8427000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R4.3871_q0_s0_none | -68379447556204232486891596252066922328021179/5052237252861601605827263267429800000000000 Ha/e | -68379447556204232486891596252066922328021179/360874089490114400416233090530700000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R4.5419_q0_s0_none | -36166120447330091489458290947419843539205657/2707579604578564303517169614984400000000000 Ha/e | -36166120447330091489458290947419843539205657/193398543184183164536940686784600000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R4.6968_q0_s0_none | -9772961034421758175494877502640661455887497/741205510926118753698231009365250000000000 Ha/e | -9772961034421758175494877502640661455887497/52943250780437053835587929240375000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R4.8516_q0_s0_none | -804843277455289106231507379788714558614764763/61787637877211226790426638917794500000000000 Ha/e | -804843277455289106231507379788714558614764763/4413402705515087627887617065556750000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R5.0065_q0_s0_none | -21691251171061844146579822018280523630412693/1684338280957335565585848074922000000000000 Ha/e | -21691251171061844146579822018280523630412693/120309877211238254684703433923000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R5.12_q0_s0_none | -293061642698683/22937600000000 Ha/e | -293061642698683/1638400000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R5.1613_q0_s0_none | -19006426561221320542013868886576495043/1491779396462018637252861602497400000 Ha/e | -19006426561221320542013868886576495043/106555671175858474089490114464100000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R5.3161_q0_s0_none | -145489370809483583070687091620497673673957/11535195056170232939327656140500000000000 Ha/e | -1018425595666385081494809641343483715717699/5767597528085116469663828070250000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R5.471_q0_s0_none | -981571311753037106923949752353304010095563191/78570156087408952717585848074922000000000000 Ha/e | -981571311753037106923949752353304010095563191/5612154006243496622684703433923000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R5.6258_q0_s0_none | -239384350780707356359916948313199378464627791/19335088373852989051313972188062000000000000 Ha/e | -239384350780707356359916948313199378464627791/1381077740989499217950998013433000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R5.7806_q0_s0_none | -4307113910167744406980781386158021024680455909/350866514047866856318002081165454500000000000 Ha/e | -4307113910167744406980781386158021024680455909/25061893860561918308428720083246750000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R5.9355_q0_s0_none | -30641982247522435681851054811210603720646971/2516426341608443640255686041326000000000000 Ha/e | -30641982247522435681851054811210603720646971/179744738686317402875406145809000000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R6.0903_q0_s0_none | -3137460646464702402700956903205252873946806117/259644203954214335287408949011447000000000000 Ha/e | -3137460646464702402700956903205252873946806117/18546014568158166806243496357960500000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R6.2452_q0_s0_none | -39300581184814857940481375967168848129501383147/3276171321540063331849323621227949000000000000 Ha/e | -39300581184814857940481375967168848129501383147/234012237252861666560665972944853500000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R6.4_q0_s0_none | -1280879106400049/107520000000000 Ha/e | -1280879106400049/7680000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/N2-R6_q0_s0_none | -2293954230000539/189000000000000 Ha/e | -2293954230000539/13500000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/O2-R2.28241_q0_s2_none | -9381459170454991133843571816541221676858183/427333610975442853467406349334703125000000 Ha/e | -9381459170454991133843571816541221676858183/26708350685965178341712896833418945312500 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/O3-ga30829_q0_s0_augccpcv5z | -6720641830583726444726471/192862108026000000000000 Ha/e | -6720641830583726444726471/8035921167750000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/O3-ga30829_q0_s0_augccpcvqz | -6720641830583726444726471/192862108026000000000000 Ha/e | -6720641830583726444726471/8035921167750000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/O3-ga30829_q0_s0_none | -6720641830583726444726471/192862108026000000000000 Ha/e | -6720641830583726444726471/8035921167750000000000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |
| Molecule/O3-w411_q0_s0_none | -698476593612990628852660423139957594713893629235067346138222073659/19851342871476037250828226376901466800316906806888287078125000000 Ha/e | -698476593612990628852660423139957594713893629235067346138222073659/827139286311501552117842765704227783346537783620345294921875000 | MOLECULE-IMS-INTERACTING | ready, original exact interacting regional proof |

### Three and four interacting IMS slabs (2026-12-25 UTC)

Disjoint localization strips permit maximum gradient cost, exact allocation and repulsion within regions. 29 independent replays; 81 losses archived. [Proof](https://github.com/jjoshua2/open-problems/tree/f9191518bc707b388330ab9aaab642550dd28f01/research/certified-molecule-ims-multi).

| QMBL instance | Certified physical lower energy | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Molecule/C2H2O2-quest_q0_s0_none | -94217905839196595294327909387729941540522030608386656889280994178944975241102390606565106624087244779125686745227278051155094688114261627507986334262246817/3105816047672113710949773814289756536425755593476796183044765513669642595768527390449182536035571748504509545996601565843858684795601609516047500000000000 Ha/e | -94217905839196595294327909387729941540522030608386656889280994178944975241102390606565106624087244779125686745227278051155094688114261627507986334262246817/103527201589070457031659127142991884547525186449226539434825517122321419858950913014972751201185724950150318199886718861461956159853386983868250000000000 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |
| Molecule/C2H6-bbmep07_q0_s0_none | -94438413947166332565151200426917883599692834180504024101903530797618923400876894484702589449254042333178947390832656715011667415039349196904817993085569665661/4389712270357549209497279654491322411174628675698817458580379073797679700050085281786082431584536499110159947483863962945218918953974648491550942000000000000 Ha/e | -94438413947166332565151200426917883599692834180504024101903530797618923400876894484702589449254042333178947390832656715011667415039349196904817993085569665661/243872903908752733860959980805073467287479370872156525476687726322093316669449182321449023976918694395008885971325775719178828830776369360641719000000000000 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |
| Molecule/C2H7N-bh76rkt19_q0_s2_none | -37042644308605927134121453663074016291860816489592170645035918363750610802686617524595539259986749516892977750018085021903945382629/1186983302340308931111849725520417637413670165366846538834141127458997869157927838835067157230418345822417002357795038625000000000 Ha/e | -37042644308605927134121453663074016291860816489592170645035918363750610802686617524595539259986749516892977750018085021903945382629/45653203936165728119686527904631447592833467898724866878236197209961456506074147647502582970400705608554500090684424562500000000 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |
| Molecule/C4H6-g7e886a_q0_s0_augccpcvqz | -5800489730586019942309432080324606985174939/157469292989834916764382493785000000000000 Ha/e | -5800489730586019942309432080324606985174939/5248976432994497225479416459500000000000 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |
| Molecule/C4H6-g7e886a_q0_s0_none | -5800489730586019942309432080324606985174939/157469292989834916764382493785000000000000 Ha/e | -5800489730586019942309432080324606985174939/5248976432994497225479416459500000000000 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |
| Molecule/C4H6-quest_q0_s0_none | -84558348862515726825866863995413960847167027539024488105743289951780438457453056186571937921216784094467926209403408582038705884602947245537633916937077880981849089455465661584343792759980817587600013180477153110936733075923366270779886714280796894686751/3004586883492345264480051652722674431893319774432196655777197613942422370460589025962749324585560601829171924105030494449621007480576732603725136235522812204496259314279193602332469534542369391107493694235105606176357587710143746610139054215000000000000 Ha/e | -84558348862515726825866863995413960847167027539024488105743289951780438457453056186571937921216784094467926209403408582038705884602947245537633916937077880981849089455465661584343792759980817587600013180477153110936733075923366270779886714280796894686751/100152896116411508816001721757422481063110659147739888525906587131414079015352967532091644152852020060972397470167683148320700249352557753457504541184093740149875310475973120077748984484745646370249789807836853539211919590338124887004635140500000000000 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |
| Molecule/C4H6-s22n16_q0_s0_none | -128880981831733824170363474419911374982441044104998188074438405547381954888330672197064377915674856068787741303051894623292195054507177787031779534788473558375111158516708692346165132214654525354499095950529191876122864945620720309061336715224674113054333329870927177108107261024086018823477128597526468203089587364375462883255588918953/4278512187437084215582155015898419275036182582604386048557845794933369153503121989318051392390161171689784386100335431305432999695481323507831013677732707885611412404015898991647795401143328003361542147584751207910080256442043504458505446494396650079953905483461258437201299712539934160582277269096415506133659906718178410000000000000 Ha/e | -128880981831733824170363474419911374982441044104998188074438405547381954888330672197064377915674856068787741303051894623292195054507177787031779534788473558375111158516708692346165132214654525354499095950529191876122864945620720309061336715224674113054333329870927177108107261024086018823477128597526468203089587364375462883255588918953/142617072914569473852738500529947309167872752753479534951928193164445638450104066310601713079672039056326146203344514376847766656516044116927700455924423596187047080133863299721593180038110933445384738252825040263669341881401450148616848216479888335998463516115375281240043323751331138686075908969880516871121996890605947000000000000 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |
| Molecule/CH3F2-bh76fch3fcomp_q-1_s0_none | -9406486771744302718819837105133914780785815748123944092673631460824921017681099477/374763822764664281237063548183720655386459293573634117771639955953139400000000000 Ha/e | -9406486771744302718819837105133914780785815748123944092673631460824921017681099477/13384422241595152901323698149418594835230689056201218491844284141183550000000000 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |
| Molecule/CH3F2-bh76fch3fts_q-1_s0_none | -3674531463827409698636883300280532752674083567031262236515104935655687852517540600166188473645648314064642530865382423189/155827024488488430925821166361932165576135797139526008979725237523979901679567065739320387904927968449042708000000000000 Ha/e | -3674531463827409698636883300280532752674083567031262236515104935655687852517540600166188473645648314064642530865382423189/5565250874588872533065041655783291627719135612125928892133044197284996488555966633547156710890284587465811000000000000 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep00_q0_s0_none | -870185928733753450384203435840170941723181406907361899327271256631397850981321124323838691996624718350566958297901442671970235818961996620514224715561152637629171805170178640451684433622184577/28726940853319191046922983016872338384292937385109806690511341363139695919648295444820984227679415277035170116137105700231827002078512268203125889229064762116858357720711150107124000000000000 Ha/e | -870185928733753450384203435840170941723181406907361899327271256631397850981321124323838691996624718350566958297901442671970235818961996620514224715561152637629171805170178640451684433622184577/1196955868888299626955124292369680766012205724379575278771305890130820663318678976867541009486642303209798754839046070842992791753271344508463578717877698421535764905029631254463500000000000 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep06_q0_s0_none | -1635774078987124572772317605361840327686521120786722154270936602023963535036180918769081562111652346410676626048363895353597105338336202269527573828973678126437009254727826263722552839857983450708943841/50200240330257575797195763924720015116208398003017439912245062150021830198882844411619813593599384324252256981713936720348433085282852280473694944184065758890730964279907258119283955971224000000000000 Ha/e | -1635774078987124572772317605361840327686521120786722154270936602023963535036180918769081562111652346410676626048363895353597105338336202269527573828973678126437009254727826263722552839857983450708943841/2091676680427398991549823496863333963175349916792393329676877589584242924953451850484158899733307680177177374238080696681184711886785511686403956007669406620447123511662802421636831498801000000000000 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep07_q0_s0_none | -3479610732582624368391519716444648239893670050939880096818816293330775949279362381533987016377267497323914812309391623319984563381404500649624013495314853112333345782742224926210149699640179621335832353871/110219497204504820164704872641659053749538571407877482953159641119986073388214538773464233743935077611964865846503370506866847607705172217261169305476361630664036717480696925447942577293285149000000000000 Ha/e | -3479610732582624368391519716444648239893670050939880096818816293330775949279362381533987016377267497323914812309391623319984563381404500649624013495314853112333345782742224926210149699640179621335832353871/4592479050187700840196036360069127239564107141994895123048318379999419724508939115561009739330628233831869410270973771119451983654382175719215387728181734611001529895029038560330940720553547875000000000 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep08_q0_s0_none | -2451892326944204869039355637256690230521390734395544908129648876528465301590723909320995334377238977049665571643006806254490681895458067295335848582891303068847707292569167917802762879594978751210085577631/74747834557485743363347493697497270411171980565591903634747920248254094897277554702076872577538697991619171632466167332885822570178555782310606013547762998340073642126522798853463511243882616000000000000 Ha/e | -2451892326944204869039355637256690230521390734395544908129648876528465301590723909320995334377238977049665571643006806254490681895458067295335848582891303068847707292569167917802762879594978751210085577631/3114493106561905973472812237395719600465499190232995984781163343677253954053231445919869690730779082984132151352756972203575940424106490929608583897823458264169735088605116618894312968495109000000000000 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep09_q0_s0_none | -23014892162899315741877347395499426837678212772476824820086111241933437962395005578831547869175946220356360839498130212199864712924543096273686230131491859962708244982578761484549440889189970424190228531079/718390541467490404285353200765154869716623890183894241377134141544763642047202376819105052220154692147828035347813849007862982348471366615408577911749949295661129016734080045476806898540405224000000000000 Ha/e | -23014892162899315741877347395499426837678212772476824820086111241933437962395005578831547869175946220356360839498130212199864712924543096273686230131491859962708244982578761484549440889189970424190228531079/29932939227812100178556383365214786238192662090995593390713922564365151751966765700796043842506445506159501472825577041994290931186306942308690746322914553985880375697253335228200287439183551000000000000 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep10_q0_s0_none | -35267858933111632944590386572119984876514606898712271976577830013065359123388096201898776053606044919320667753310853037496848026945438211214215096736765637194419028310652402992656511963272574491678109521/1029742517682062159538849352302993159545607671719432274112922835739426911502234692741505787864484317726704127010874368414184031483464642049099791040917108742423785672515530892340082374839967000000000000 Ha/e | -35267858933111632944590386572119984876514606898712271976577830013065359123388096201898776053606044919320667753310853037496848026945438211214215096736765637194419028310652402992656511963272574491678109521/42905938236752589980785389679291381647733652988309678088038451489142787979259778864229407827686846571946005292119765350591001311811026752045824626704879530934324403021480453847503432284998625000000000 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep11_q0_s0_none | -120221519788626791781655046681852110339267222092079024198395018936963666870240650794509018900609793807009854591456137863423832023565679917228000845350710287799925497466509442953299177831834861905084029/3603010760065711525071174974295385448996266683694120053909582077187641042121153645165415738927258540795454980479905321800247591194622264670757811812224436609465961045826444934041048152892000000000000 Ha/e | -120221519788626791781655046681852110339267222092079024198395018936963666870240650794509018900609793807009854591456137863423832023565679917228000845350710287799925497466509442953299177831834861905084029/150125448336071313544632290595641060374844445153921668912899253216151710088381401881892322455302439199810624186662721741676982966442594361281575492176018192061081710242768538918377006370500000000000 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep15_q0_s0_none | -30136110170198427089226005403776956869116545114580682140480404319087557699428932735383621099318498143680195811350041002246079723152090192670094263393204532411673762748283501304590610781950619/919569036534462042090871542583028800570877673240214222147554750290280838279512491984671170749145192315409220338148401811711376362524090070941995901424309613788021207546313264552000000000000 Ha/e | -30136110170198427089226005403776956869116545114580682140480404319087557699428932735383621099318498143680195811350041002246079723152090192670094263393204532411673762748283501304590610781950619/38315376522269251753786314274292866690453236385008925922814781262095034928313020499361298781214383013142050847422850075487974015105170419622583162559346233907834216981096386023000000000000 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep16_q0_s0_none | -5308016394650637812659236790342713769443273028280410280156604470099105713620561661311974950296489943670164737110111086698477895943/161076918774641899135963049018760015857340472062295155999171200099259904841105086400837194076382577384336792701609144000000000000 Ha/e | -5308016394650637812659236790342713769443273028280410280156604470099105713620561661311974950296489943670164737110111086698477895943/6711538282276745797331793709115000660722519669262298166632133337469162701712711933368216419849274057680699695900381000000000000 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |
| Molecule/CLiN-licn0_q0_s0_none | -7489646624293060704116611465330622780042477611213066141858944733439393322171221/403725005134868594217829084074518315875981239283994188335689195558000000000000 Ha/e | -7489646624293060704116611465330622780042477611213066141858944733439393322171221/25232812820929287138614317754657394742248827455249636770980574722375000000000 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |
| Molecule/CLiN-licn1_q0_s0_none | -573393172552713243952214183027834121459423909176352939517190985332966131397131957/31054224018944071181007531626237872366771037747390744595992346598526000000000000 Ha/e | -573393172552713243952214183027834121459423909176352939517190985332966131397131957/1940889001184004448812970726639867022923189859211921537249521662407875000000000 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |
| Molecule/CLiN-licn2_q0_s0_none | -3844817643138812915957266801294545676438236004180579384295347662289603951784519/209097256941736513377233448307403798562704397394255731595970292144000000000000 Ha/e | -3844817643138812915957266801294545676438236004180579384295347662289603951784519/13068578558858532086077090519212737410169024837140983224748143259000000000000 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |
| Molecule/CLiN-licn3_q0_s0_none | -1175080927100534836961229466365369668918621989136942775246561187311857771355551437/64349255111940694853048078552119892981088366766642994976904851369552000000000000 Ha/e | -1175080927100534836961229466365369668918621989136942775246561187311857771355551437/4021828444496293428315504909507493311318022922915187186056553210597000000000000 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |
| Molecule/CLiN-licn4_q0_s0_none | -235829588132244577178091938189521450986608550990889100739161141007526995087/12989843279550729733665185479795204481615243550656165663231564000000000000 Ha/e | -235829588132244577178091938189521450986608550990889100739161141007526995087/811865204971920608354074092487200280100952721916010353951972750000000000 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |
| Molecule/HN2O-bh76n2ohts_q0_s1_none | -14328111394156854814693156981752115772055965292815154431966887/498620161993325357012287818740587837830288886495500000000000 Ha/e | -14328111394156854814693156981752115772055965292815154431966887/21679137477970667696186426901764688601316908108500000000000 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |
| Molecule/HN3-w411_q0_s0_none | -119606609070705740204504891826472478880220077695094451679702408376288871227982214831292417658470404801126733665593829072791945937843/4567396675481838250454882646485989995288638275682927889887291667644420819067552571395398119661431470687112926428189486500000000000 Ha/e | -119606609070705740204504891826472478880220077695094451679702408376288871227982214831292417658470404801126733665593829072791945937843/207608939794629011384312847567544999785847194349223994994876893983837309957616025972518096348246885031232405746735885750000000000 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |
| Molecule/O3-ga30829_q0_s0_augccpcv5z | -55130364337664626901101/1794778759125000000000 Ha/e | -55130364337664626901101/74782448296875000000 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |
| Molecule/O3-ga30829_q0_s0_augccpcvqz | -55130364337664626901101/1794778759125000000000 Ha/e | -55130364337664626901101/74782448296875000000 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |
| Molecule/O3-ga30829_q0_s0_none | -55130364337664626901101/1794778759125000000000 Ha/e | -55130364337664626901101/74782448296875000000 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |
| Molecule/O3-w411_q0_s0_none | -5050844377412636703751635451204033168266514937/161833628398456013134870974916063792968750000 Ha/e | -5050844377412636703751635451204033168266514937/6743067849935667213952957288169324707031250 | MOLECULE-IMS-MULTI | ready, original rigorous continuum floor |

### Radial shell screened continuum atom and ion certificates (2026-12-25 UTC)

Onsager Coulomb smearing and positive reference screening combined with rational continuum nodal Schur/inertia spectral lower bounds. Full 46-sector independent replay, 644 exact pivots, 22 official atom improvements of 33 tested. [Proof](https://github.com/jjoshua2/open-problems/tree/f9191518bc707b388330ab9aaab642550dd28f01/research/certified-atom-radial-shell-screening). Atom physical values and storage totals are both Hartree.

| QMBL instance | Certified physical lower energy | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Atom/Al_q0_s1_none | -29306389577141944431151578336915592071707/109708279381006901224848102393600000000 Ha | -29306389577141944431151578336915592071707/109708279381006901224848102393600000000 | ATOM-SHELL-SCREEN | ready, original rigorous continuum floor |
| Atom/Ar_q0_s0_none | -78240399384249408711843688912786747158091/137135349226258626531060127992000000000 Ha | -78240399384249408711843688912786747158091/137135349226258626531060127992000000000 | ATOM-SHELL-SCREEN | ready, original rigorous continuum floor |
| Atom/Cl_q0_s1_none | -11403427646350054467881541053172131258027/22855891537709771088510021332000000000 Ha | -11403427646350054467881541053172131258027/22855891537709771088510021332000000000 | ATOM-SHELL-SCREEN | ready, original rigorous continuum floor |
| Atom/Co_q0_s3_none | -269428048789518007492094040766906664901539/182847132301678168708080170656000000000 Ha | -269428048789518007492094040766906664901539/182847132301678168708080170656000000000 | ATOM-SHELL-SCREEN | ready, original rigorous continuum floor |
| Atom/Co_q1_s2_none | -283802262149634972523813874787236861409799/192730761074741853503111531232000000000 Ha | -283802262149634972523813874787236861409799/192730761074741853503111531232000000000 | ATOM-SHELL-SCREEN | ready, original rigorous continuum floor |
| Atom/F_q0_s1_none | -746111410444650338487840434160447863/6590669192659311619899561600000000 Ha | -746111410444650338487840434160447863/6590669192659311619899561600000000 | ATOM-SHELL-SCREEN | ready, original rigorous continuum floor |
| Atom/Fe_q0_s4_none | -3946183762174157185865940564163368813213/2927355566406177577838721944000000000 Ha | -3946183762174157185865940564163368813213/2927355566406177577838721944000000000 | ATOM-SHELL-SCREEN | ready, original rigorous continuum floor |
| Atom/Fe_q1_s5_none | -1724451232654875514997638774766025580897/1280718060302702690304440850500000000 Ha | -1724451232654875514997638774766025580897/1280718060302702690304440850500000000 | ATOM-SHELL-SCREEN | ready, original rigorous continuum floor |
| Atom/K_q0_s1_none | -23859321239762649381589909739216625901273/36876732565044336546167429376000000000 Ha | -23859321239762649381589909739216625901273/36876732565044336546167429376000000000 | ATOM-SHELL-SCREEN | ready, original rigorous continuum floor |
| Atom/K_q1_s0_none | -22332716597719407951681610312705869088001/34553788781419496448771055872000000000 Ha | -22332716597719407951681610312705869088001/34553788781419496448771055872000000000 | ATOM-SHELL-SCREEN | ready, original rigorous continuum floor |
| Atom/Mg_q0_s0_none | -490900361053190724606898030528256289281/2211860471391268169855808516000000000 Ha | -490900361053190724606898030528256289281/2211860471391268169855808516000000000 | ATOM-SHELL-SCREEN | ready, original rigorous continuum floor |
| Atom/Na_q0_s1_none | -2139250281680256239566081387959498664809/11796589180753430239230978752000000000 Ha | -2139250281680256239566081387959498664809/11796589180753430239230978752000000000 | ATOM-SHELL-SCREEN | ready, original rigorous continuum floor |
| Atom/Ne_q0_s0_none | -125129261641059553526124901900625733143/860457093184367852743906685440000000 Ha | -125129261641059553526124901900625733143/860457093184367852743906685440000000 | ATOM-SHELL-SCREEN | ready, original rigorous continuum floor |
| Atom/Ni_q0_s2_none | -336804566538420361775404367880956370278363/209736416463689664106327254576000000000 Ha | -336804566538420361775404367880956370278363/209736416463689664106327254576000000000 | ATOM-SHELL-SCREEN | ready, original rigorous continuum floor |
| Atom/Ni_q1_s1_none | -1753059735293587910031874301350248014517/1092377169081717000553787784250000000 Ha | -1753059735293587910031874301350248014517/1092377169081717000553787784250000000 | ATOM-SHELL-SCREEN | ready, original rigorous continuum floor |
| Atom/P_q0_s3_none | -13075866563062712136247131010536986806283/35106649401922208391951392765952000000 Ha | -13075866563062712136247131010536986806283/35106649401922208391951392765952000000 | ATOM-SHELL-SCREEN | ready, original rigorous continuum floor |
| Atom/S_q0_s2_none | -90475405360030753497458166858644200962269/208968151201917907094948766464000000000 Ha | -90475405360030753497458166858644200962269/208968151201917907094948766464000000000 | ATOM-SHELL-SCREEN | ready, original rigorous continuum floor |
| Atom/Si_q0_s2_none | -35696667748457967613173457096907060418321/112521312185648103820357028096000000000 Ha | -35696667748457967613173457096907060418321/112521312185648103820357028096000000000 | ATOM-SHELL-SCREEN | ready, original rigorous continuum floor |
| Atom/V_q0_s3_none | -9281620710514981804575871907728010325861/9177655289273421595386263392000000000 Ha | -9281620710514981804575871907728010325861/9177655289273421595386263392000000000 | ATOM-SHELL-SCREEN | ready, original rigorous continuum floor |
| Atom/V_q1_s4_none | -60044127437140538713032431824622208272663/59425317998045404830126055463200000000 Ha | -60044127437140538713032431824622208272663/59425317998045404830126055463200000000 | ATOM-SHELL-SCREEN | ready, original rigorous continuum floor |
| Atom/Zn_q0_s0_none | -32414225538387675226975297938271302113/17141918653282328316382515999000000 Ha | -32414225538387675226975297938271302113/17141918653282328316382515999000000 | ATOM-SHELL-SCREEN | ready, original rigorous continuum floor |
| Atom/Zn_q1_s1_none | -54335056196173530648704938748192576639/28754186128086486208125510708000000 Ha | -54335056196173530648704938748192576639/28754186128086486208125510708000000 | ATOM-SHELL-SCREEN | ready, original rigorous continuum floor |

### Screened shell molecular continuum transfer (2026-12-25 UTC)

Exact same-spin united-atom transfer; all 1,842 nuclear pair floors independently checked across 254 input geometries, 30 still strengthen the latest IMS frontier. [Proof](https://github.com/jjoshua2/open-problems/tree/f9191518bc707b388330ab9aaab642550dd28f01/research/certified-atom-radial-shell-screening).

| QMBL instance | Certified physical lower energy | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Molecule/AlH-R3.11389_q0_s0_none | -880672727757326262561948111543078144954089/39382459264976836337124959833600000000000 Ha/e | -880672727757326262561948111543078144954089/2813032804641202595508925702400000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/BeO-R2.115_q0_s0_none | -11435871495781092570142742516528881339769/663558141417380450956742554800000000000 Ha/e | -11435871495781092570142742516528881339769/55296511784781704246395212900000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/C2-R1.88066_q0_s0_none | -11214008685016704862589502823221363413873/663558141417380450956742554800000000000 Ha/e | -11214008685016704862589502823221363413873/55296511784781704246395212900000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/C2-R1.88066_q0_s2_none | -2778233740960493108790558439011865378643579/164562419071510351837272153590400000000000 Ha/e | -2778233740960493108790558439011865378643579/13713534922625862653106012799200000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/CH4-g622e3f_q0_s0_augccpcv5z | -354890992297857292590711931320291625170787/26889284162011495398247083920000000000000 Ha/e | -354890992297857292590711931320291625170787/2688928416201149539824708392000000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/CH4-g622e3f_q0_s0_augccpcvqz | -354890992297857292590711931320291625170787/26889284162011495398247083920000000000000 Ha/e | -354890992297857292590711931320291625170787/2688928416201149539824708392000000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/CH4-g622e3f_q0_s0_none | -354890992297857292590711931320291625170787/26889284162011495398247083920000000000000 Ha/e | -354890992297857292590711931320291625170787/2688928416201149539824708392000000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/ClH-R2.40864_q0_s0_none | -1207382974653684511559610258360013713845671/38569316969885238711860660997750000000000 Ha/e | -1207382974653684511559610258360013713845671/2142739831660291039547814499875000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/FH-R1.73055_q0_s0_none | -377044763572089115300543782903156761335147/26889284162011495398247083920000000000000 Ha/e | -377044763572089115300543782903156761335147/2688928416201149539824708392000000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/FH-R1.7325_q0_s0_none | -377060490668409808713079554947215435438027/26889284162011495398247083920000000000000 Ha/e | -377060490668409808713079554947215435438027/2688928416201149539824708392000000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/FH2-bh76hfhts_q0_s1_none | -23155669666798746957408397153950505078319/1474573647594178779903872344000000000000 Ha/e | -254712366334786216531492368693455555861509/1474573647594178779903872344000000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/H2O-cccbdbexp_q0_s0_none | -366318944161534127719475730336409355980099/26889284162011495398247083920000000000000 Ha/e | -366318944161534127719475730336409355980099/2688928416201149539824708392000000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/H2O-g1d3d4c_q0_s0_none | -366353773725257594914787591656308251979923/26889284162011495398247083920000000000000 Ha/e | -366353773725257594914787591656308251979923/2688928416201149539824708392000000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/H2O-ge8915f_q0_s0_6311g | -14652171955309605338875910997049578016203/1075571366480459815929883356800000000000 Ha/e | -14652171955309605338875910997049578016203/107557136648045981592988335680000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/H2O-ge8915f_q0_s0_none | -14652171955309605338875910997049578016203/1075571366480459815929883356800000000000 Ha/e | -14652171955309605338875910997049578016203/107557136648045981592988335680000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/H2O-ge8915f_q0_s0_roosaugdzano | -14652171955309605338875910997049578016203/1075571366480459815929883356800000000000 Ha/e | -14652171955309605338875910997049578016203/107557136648045981592988335680000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/H2O-quest_q0_s0_none | -366353774809003303780498902187258722291603/26889284162011495398247083920000000000000 Ha/e | -366353774809003303780498902187258722291603/2688928416201149539824708392000000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/H2S-cccbdbexp_q0_s0_none | -955799545487478391295363941190598143285393/30855453575908190969488528798200000000000 Ha/e | -955799545487478391295363941190598143285393/1714191865328232831638251599900000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/H3N-cccbdbexp_q0_s0_none | -358885509203202415102420271431100929259803/26889284162011495398247083920000000000000 Ha/e | -358885509203202415102420271431100929259803/2688928416201149539824708392000000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/H3N-g4865db_q0_s0_augccpcv5z | -359018363800286025592009891326125465695859/26889284162011495398247083920000000000000 Ha/e | -359018363800286025592009891326125465695859/2688928416201149539824708392000000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/H3N-g4865db_q0_s0_augccpcvqz | -359018363800286025592009891326125465695859/26889284162011495398247083920000000000000 Ha/e | -359018363800286025592009891326125465695859/2688928416201149539824708392000000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/H3N-g4865db_q0_s0_none | -359018363800286025592009891326125465695859/26889284162011495398247083920000000000000 Ha/e | -359018363800286025592009891326125465695859/2688928416201149539824708392000000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/H3N-gcfe3f5_q0_s0_none | -358878106660821308860978286737442343285083/26889284162011495398247083920000000000000 Ha/e | -358878106660821308860978286737442343285083/2688928416201149539824708392000000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/H3P-cccbdbexp_q0_s0_none | -9479615844586553984286985032453903700876163/308554535759081909694885287982000000000000 Ha/e | -9479615844586553984286985032453903700876163/17141918653282328316382515999000000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/H4Si-cccbdbexp_q0_s0_none | -9414265208472639728231686124086264211286959/308554535759081909694885287982000000000000 Ha/e | -9414265208472639728231686124086264211286959/17141918653282328316382515999000000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/HMg-R3.26866_q0_s1_none | -3612953156328477037447532387492579872707391/178275953994136214490378166389600000000000 Ha/e | -3612953156328477037447532387492579872707391/13713534922625862653106012799200000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/HNa-R3.56667_q0_s0_none | -4840787399304063455275899800758326954689/265423256566952180382697021920000000000 Ha/e | -4840787399304063455275899800758326954689/22118604713912681698558085160000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/N2-R1.6_q0_s0_none | -32250702562772494433675023111467060418321/1575298370599073453484998393344000000000 Ha/e | -32250702562772494433675023111467060418321/112521312185648103820357028096000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/N2-R1.7548_q0_s0_none | -4069344789306652378647792778895570640194637/196912296324884181685624799168000000000000 Ha/e | -4069344789306652378647792778895570640194637/14065164023206012977544628512000000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |
| Molecule/N2-R1.9097_q0_s0_none | -4101188466002795466844921558131803970753101/196912296324884181685624799168000000000000 Ha/e | -4101188466002795466844921558131803970753101/14065164023206012977544628512000000000000 | MOLECULE-SHELL-SCREEN | ready, original rigorous continuum floor |

### Finite water basis density-matrix variance certificate (2026-12-25 UTC)

Water 6-311G only: outward-directed independent Gaussian integral enclosures, P/G positivity, exact PSD residual and retained noncommuting density fluctuation. [Proof](https://github.com/jjoshua2/open-problems/tree/f9191518bc707b388330ab9aaab642550dd28f01/research/certified-molecule-rdm-variance). Not a continuum bound.

| QMBL instance | Certified physical lower energy | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Molecule/H2O-ge8915f_q0_s0_6311g | -15974641/2000000 Ha/e | -15974641/200000 | MOLECULE-PG-VARIANCE | ready, finite 6-311G basis only; exact dual and interval proof |

### Capped-radius atomic continuum radial shell bounds (2026-12-25 UTC)

Capped-radius smearing removes excess near-nucleus self attraction. 42 independently verified atomic sector witnesses, 588 exact radial checks; 30 official improvements, 3 official losses retained. Additional independent audit passed 21,430 exact rational monotonicity/transition stress values and five representative certificate replays. [Proof and archive](https://github.com/jjoshua2/open-problems/tree/a5a6d85332a6ec51c9a0222deff82562772b3eac/research/certified-shell-capped-ims-synergy). Physical and storage energies both total Ha.

| QMBL instance | Certified physical lower energy | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Atom/Al_q0_s1_none | -973059223770894412259684135395792217/3719795659304007213287855680000000 Ha | -973059223770894412259684135395792217/3719795659304007213287855680000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/Ar_q0_s0_none | -323259238697462997050433851779174577/574956706121930857323181440000000 Ha | -323259238697462997050433851779174577/574956706121930857323181440000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/B_q0_s1_none | -430481071377463322465199577823893449/15495480142899533006832250880000000 Ha | -430481071377463322465199577823893449/15495480142899533006832250880000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/C_q0_s0_none | -2122980524335276919497692302114050617/50360310464423482272204815360000000 Ha | -2122980524335276919497692302114050617/50360310464423482272204815360000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/C_q0_s2_none | -2122980524335276919497692302114050617/50360310464423482272204815360000000 Ha | -2122980524335276919497692302114050617/50360310464423482272204815360000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/C_q1_s1_none | -7357428045008831208092041397623640971/177742272227376996254840524800000000 Ha | -7357428045008831208092041397623640971/177742272227376996254840524800000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/Cl_q0_s1_none | -2270046688455983189291851972799982483/4620864173048456165574976000000000 Ha | -2270046688455983189291851972799982483/4620864173048456165574976000000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/Co_q0_s3_none | -1120952594348528507374356558667543001413/767207854731451487740620234000000000 Ha | -1120952594348528507374356558667543001413/767207854731451487740620234000000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/Co_q1_s2_none | -1492796615899365061601321109305299985857/1022943806308601983654160312000000000 Ha | -1492796615899365061601321109305299985857/1022943806308601983654160312000000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/F_q0_s1_none | -1434214801099198551007539610282076537/13080600120629475914858393600000000 Ha | -1434214801099198551007539610282076537/13080600120629475914858393600000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/Fe_q0_s4_none | -12199606698072246951560769288182810433/9133426842041089139769288500000000 Ha | -12199606698072246951560769288182810433/9133426842041089139769288500000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/Fe_q1_s5_none | -31001481836362105973399696529320132271/23248722870650045083049098000000000 Ha | -31001481836362105973399696529320132271/23248722870650045083049098000000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/K_q0_s1_none | -195815110525277653293926723445103530979/306883141892580595096248093600000000 Ha | -195815110525277653293926723445103530979/306883141892580595096248093600000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/K_q1_s0_none | -3128830147252492803169333647529891745281/4910130270281289521539969497600000000 Ha | -3128830147252492803169333647529891745281/4910130270281289521539969497600000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/Mg_q0_s0_none | -200463228764337861355615419061715207/924346812929459623783879800000000 Ha | -200463228764337861355615419061715207/924346812929459623783879800000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/N_q0_s1_none | -14945427750620862948913445115883626397/247673658021754830846908928000000000 Ha | -14945427750620862948913445115883626397/247673658021754830846908928000000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/N_q0_s3_none | -14945427750620862948913445115883626397/247673658021754830846908928000000000 Ha | -14945427750620862948913445115883626397/247673658021754830846908928000000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/Na_q0_s1_none | -17018358266347936283981634436838663679/96277064123162539638038617600000000 Ha | -17018358266347936283981634436838663679/96277064123162539638038617600000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/Ne_q0_s0_none | -24782059734112165450980457540845850807/175361795367188911483570339200000000 Ha | -24782059734112165450980457540845850807/175361795367188911483570339200000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/Ni_q0_s2_none | -1515826367989797919579436608218029397/951354388568799798794848000000000 Ha | -1515826367989797919579436608218029397/951354388568799798794848000000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/Ni_q1_s1_none | -6529265479418899990831508082178626839/4102715800702949132302782000000000 Ha | -6529265479418899990831508082178626839/4102715800702949132302782000000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/O_q0_s0_none | -15155807118065299215057816923233213/183228344422133826713497600000000 Ha | -15155807118065299215057816923233213/183228344422133826713497600000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/O_q0_s2_none | -15155807118065299215057816923233213/183228344422133826713497600000000 Ha | -15155807118065299215057816923233213/183228344422133826713497600000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/P_q0_s3_none | -4188190013325312339843209383190631947/11445525105550791425501094400000000 Ha | -4188190013325312339843209383190631947/11445525105550791425501094400000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/S_q0_s2_none | -245992421446187488565676446149109747/577608021631057020696872000000000 Ha | -245992421446187488565676446149109747/577608021631057020696872000000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/Si_q0_s2_none | -157291213996013260651152642995979123/505407018927174893109763000000000 Ha | -157291213996013260651152642995979123/505407018927174893109763000000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/V_q0_s3_none | -3651867493257444872830860537718889983/3653370736816435655907715400000000 Ha | -3651867493257444872830860537718889983/3653370736816435655907715400000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/V_q1_s4_none | -510491084829060816513153605282639804193/511471903154300991827080156000000000 Ha | -510491084829060816513153605282639804193/511471903154300991827080156000000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/Zn_q0_s0_none | -14410772904388819872574223109945942259/7672078547314514877406202340000000 Ha | -14410772904388819872574223109945942259/7672078547314514877406202340000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |
| Atom/Zn_q1_s1_none | -28786680997677624936998642314022021203/15344157094629029754812404680000000 Ha | -28786680997677624936998642314022021203/15344157094629029754812404680000000 | ATOM-SHELL-CAPPED | ready, original rigorous continuum floor |

### Capped shell and multiple-region IMS molecular synergy (2026-12-25 UTC)

Use exact shell radial floors for every allowed local spin occupation and max with existing exponential and bare tables. 218 distinct strict wins after comparing both geometric methods and direct capped transfer. 157 two-slab, 26 multisite, 35 direct. [Proof and archive](https://github.com/jjoshua2/open-problems/tree/a5a6d85332a6ec51c9a0222deff82562772b3eac/research/certified-shell-capped-ims-synergy). All-electron continuum energies; finite-basis states inherit lower floor.

| QMBL instance | Certified physical lower energy | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Molecule/AlH-R3.11389_q0_s0_none | -15518121982407804763861708681558996543/707569826498044850353668200000000000 Ha/e | -15518121982407804763861708681558996543/50540701892717489310976300000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/B2-R3.00504_q0_s2_none | -5663498843600519069185353861588709296235888750999895541294158492196407/516781500926305213675539765696331399839421926908776130501120000000000 Ha/e | -5663498843600519069185353861588709296235888750999895541294158492196407/51678150092630521367553976569633139983942192690877613050112000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BH-R2.3109_q0_s0_none | -1258761145134822864096906737112991483033/188851164241588058520768057600000000000 Ha/e | -1258761145134822864096906737112991483033/31475194040264676420128009600000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BH3-cccbdbexp_q0_s0_none | -8620320290957125793260516529601359981/916141722110669133567488000000000000 Ha/e | -8620320290957125793260516529601359981/114517715263833641695936000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeH-R2.50748_q0_s1_none | -1268007168756972385286338554692203976093/242116877232805203231753920000000000000 Ha/e | -1268007168756972385286338554692203976093/48423375446561040646350784000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeH2-cccbdbexp_q0_s0_none | -1220126080980954833898720473071460926393/188851164241588058520768057600000000000 Ha/e | -1220126080980954833898720473071460926393/31475194040264676420128009600000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeO-R2.115_q0_s0_none | -23309729954070612204383119659696881491/1386520219394189435675819700000000000 Ha/e | -23309729954070612204383119659696881491/115543351616182452972984975000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeO-R2.215_q0_s0_none | -116943271359838397796838249286297134067/6932601096970947178379098500000000000 Ha/e | -116943271359838397796838249286297134067/577716758080912264864924875000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeO-R2.315_q0_s0_none | -25976065916612523617/1547476218750000000 Ha/e | -25976065916612523617/128956351562500000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeO-R2.415_q0_s0_none | -156152730356538073/9550406250000000 Ha/e | -156152730356538073/795867187500000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeO-R2.515_q0_s0_none | -69936896168707925983/4383380925000000000 Ha/e | -69936896168707925983/365281743750000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeO-R2.615_q0_s0_none | -4517735696775008403/288915006250000000 Ha/e | -13553207090325025209/72228751562500000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeO-R2.715_q0_s0_none | -3176093889882202493/207622837500000000 Ha/e | -3176093889882202493/17301903125000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeO-R2.815_q0_s0_none | -37630207874786872573/2510988796875000000 Ha/e | -37630207874786872573/209249066406250000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeO-R2.915_q0_s0_none | -9595266076764760543/652741375000000000 Ha/e | -28785798230294281629/163185343750000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeO-R3.015_q0_s0_none | -1848082237189593637/128020668750000000 Ha/e | -1848082237189593637/10668389062500000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeO-R3.115_q0_s0_none | -116358243160338606827/8199225125000000000 Ha/e | -349074729481015820481/2049806281250000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeO-R3.215_q0_s0_none | -7068485946678309721/503890968750000000 Ha/e | -7068485946678309721/41990914062500000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeO-R3.315_q0_s0_none | -22193692611509246273/1607174156250000000 Ha/e | -22193692611509246273/133931179687500000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeO-R3.415_q0_s0_none | -92822072137939473643/6822401625000000000 Ha/e | -92822072137939473643/568533468750000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeO-R3.515_q0_s2_none | -10773748492870024457/803089625000000000 Ha/e | -32321245478610073371/200772406250000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeO-R4.015_q0_s0_none | -17331744291105374157/1362159012500000000 Ha/e | -51995232873316122471/340539753125000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeO-R4.015_q0_s2_none | -17331744291105374157/1362159012500000000 Ha/e | -51995232873316122471/340539753125000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeO-R4.515_q0_s2_none | -4336129740230066453/356741437500000000 Ha/e | -4336129740230066453/29728453125000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeO-R5.015_q0_s2_none | -66913914338283318397/5705957296875000000 Ha/e | -66913914338283318397/475496441406250000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeO-R5.515_q0_s2_none | -208637064406998255608901631137481072468813199/18390673362523094554686732135168000000000000 Ha/e | -208637064406998255608901631137481072468813199/1532556113543591212890561011264000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeO-R6.015_q0_s2_none | -1190089940764146603253/106709051109375000000 Ha/e | -1190089940764146603253/8892420925781250000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeO-R6.515_q0_s2_none | -93112894348487929724679494637598345559437557/8554885135912461780461957785856000000000000 Ha/e | -279338683045463789174038483912795036678312671/2138721283978115445115489446464000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeO-R7.015_q0_s2_none | -5205277547827870603832793676142119378347299/487789124308021507472972959488000000000000 Ha/e | -5205277547827870603832793676142119378347299/40649093692335125622747746624000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeO-R7.515_q0_s2_none | -7960003168100673089315824500188578227166411/758843211691950208542091083110400000000000 Ha/e | -7960003168100673089315824500188578227166411/63236934307662517378507590259200000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeO-R8.015_q0_s2_none | -348068788508403293720136678251610526368717/33630371634443920023388846745600000000000 Ha/e | -1044206365525209881160410034754831579106151/8407592908610980005847211686400000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeO-R8.515_q0_s2_none | -2393575790301550060115455031643652242118541/234441394212428966223055659264000000000000 Ha/e | -2393575790301550060115455031643652242118541/19536782851035747185254638272000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/BeO-R9.015_q0_s2_none | -15020389685472665140987786277107177491779351/1489100877756431107711696048896000000000000 Ha/e | -15020389685472665140987786277107177491779351/124091739813035925642641337408000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R1.88066_q0_s0_none | -22846142434219871634903660766795515397/1386520219394189435675819700000000000 Ha/e | -22846142434219871634903660766795515397/115543351616182452972984975000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R1.88066_q0_s2_none | -22134067534595209945815651507585854213/1344504455170123089140188800000000000 Ha/e | -22134067534595209945815651507585854213/112042037930843590761682400000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R2.11574_q0_s0_none | -101149353003995253865738221564056580225962842170557467445201557751521/6099299365519113609117683512847327676090459259338593184000000000000 Ha/e | -101149353003995253865738221564056580225962842170557467445201557751521/508274947126592800759806959403943973007538271611549432000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R2.11574_q0_s2_none | -101149353003995253865738221564056580225962842170557467445201557751521/6099299365519113609117683512847327676090459259338593184000000000000 Ha/e | -101149353003995253865738221564056580225962842170557467445201557751521/508274947126592800759806959403943973007538271611549432000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R2.11725_q0_s0_none | -2338700946210862176150022424434718401870576857271968324068686585663062911/141095236068808924749523392116192626243700743918583737684064000000000000 Ha/e | -7016102838632586528450067273304155205611730571815904972206059756989188733/35273809017202231187380848029048156560925185979645934421016000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R2.11725_q0_s2_none | -2338700946210862176150022424434718401870576857271968324068686585663062911/141095236068808924749523392116192626243700743918583737684064000000000000 Ha/e | -7016102838632586528450067273304155205611730571815904972206059756989188733/35273809017202231187380848029048156560925185979645934421016000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R2.23328_q0_s0_none | -50135957856015359861924731139227202568886334667096811181734654146763/3139670823395089375890315848444330587235036639273685779200000000000 Ha/e | -150407873568046079585774193417681607706659004001290433545203962440289/784917705848772343972578962111082646808759159818421444800000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R2.23328_q0_s2_none | -50135957856015359861924731139227202568886334667096811181734654146763/3139670823395089375890315848444330587235036639273685779200000000000 Ha/e | -150407873568046079585774193417681607706659004001290433545203962440289/784917705848772343972578962111082646808759159818421444800000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R2.23422_q0_s0_none | -2488284922860355797748929860244980458407508916148181220339339677806681/155869447956837138134463922983556459956311487774121918112000000000000 Ha/e | -7464854768581067393246789580734941375222526748444543661018019033420043/38967361989209284533615980745889114989077871943530479528000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R2.23422_q0_s2_none | -2488284922860355797748929860244980458407508916148181220339339677806681/155869447956837138134463922983556459956311487774121918112000000000000 Ha/e | -7464854768581067393246789580734941375222526748444543661018019033420043/38967361989209284533615980745889114989077871943530479528000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R2.34804_q0_s0_none | -6697294664832995922358214408336025022701829301806406772588468769446239/433830344197594043918194025743336971332948461604797334624000000000000 Ha/e | -20091883994498987767074643225008075068105487905419220317765406308338717/108457586049398510979548506435834242833237115401199333656000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R2.34912_q0_s0_none | -105567144934672429729973912716670944830973952473875137222713574756597/6840398037288568373404883594307823649998336620725610528000000000000 Ha/e | -105567144934672429729973912716670944830973952473875137222713574756597/570033169774047364450406966192318637499861385060467544000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R2.34912_q0_s2_none | -105567144934672429729973912716670944830973952473875137222713574756597/6840398037288568373404883594307823649998336620725610528000000000000 Ha/e | -105567144934672429729973912716670944830973952473875137222713574756597/570033169774047364450406966192318637499861385060467544000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R2.35082_q0_s0_none | -157832724885577124031626388681099858063314016963441093224826499249107631/10231940112090888044024193385379428488283734591199900596832000000000000 Ha/e | -473498174656731372094879166043299574189942050890323279674479497747322893/2557985028022722011006048346344857122070933647799975149208000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R2.35082_q0_s2_none | -157832724885577124031626388681099858063314016963441093224826499249107631/10231940112090888044024193385379428488283734591199900596832000000000000 Ha/e | -473498174656731372094879166043299574189942050890323279674479497747322893/2557985028022722011006048346344857122070933647799975149208000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R2.46836_q0_s2_none | -37306647866835312517010062026499573809999114287565138833487470719899623/2493037788161226038444314635905591448934063654909753948108800000000000 Ha/e | -37306647866835312517010062026499573809999114287565138833487470719899623/207753149013435503203692886325465954077838637909146162342400000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R2.46874_q0_s2_none | -30704340798255257966125571547694153873126672478687270429409956360248489/2052042207718327261610776156607463340701990942209617347250176000000000 Ha/e | -30704340798255257966125571547694153873126672478687270429409956360248489/171003517309860605134231346383955278391832578517468112270848000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R2.5859_q0_s2_none | -5720672043846323975566135782118152392261358879375001782760785887041281439/394001727173888501527093299994791211525326421585405811963443200000000000 Ha/e | -5720672043846323975566135782118152392261358879375001782760785887041281439/32833477264490708460591108332899267627110535132117150996953600000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R2.58609_q0_s2_none | -9379084493188365085615746152619767150298379936736596382258086769443748059/645998877101259104583736776720475057975192620873822474902476800000000000 Ha/e | -9379084493188365085615746152619767150298379936736596382258086769443748059/53833239758438258715311398060039588164599385072818539575206400000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R2.82098_q0_s2_none | -36658641031774628423077650568004800368617498347649377231598986998376733/2664173962858748824462604158411712728916312604479097502771200000000000 Ha/e | -36658641031774628423077650568004800368617498347649377231598986998376733/222014496904895735371883679867642727409692717039924791897600000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R2.82193_q0_s2_none | -1195361478602621835975394796789847807198859043839943694451205931019051073/86890513736610582652361816401634266350152517357885664419072000000000000 Ha/e | -1195361478602621835975394796789847807198859043839943694451205931019051073/7240876144717548554363484700136188862512709779823805368256000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R3.05474_q0_s2_none | -1282723042310189415950060709621775423192148390464093263905378784289422097/97624936942752267464814738471745944608047036301976653327616000000000000 Ha/e | -1282723042310189415950060709621775423192148390464093263905378784289422097/8135411411896022288734561539312162050670586358498054443968000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R3.05607_q0_s2_none | -1003999347260845721063285444332974577801805401124199794967874520402461531/76430546249296530016740362806616979475551547393342474178304000000000000 Ha/e | -1003999347260845721063285444332974577801805401124199794967874520402461531/6369212187441377501395030233884748289629295616111872848192000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R3.29115_q0_s0_none | -25751254967843750822585080464910745095109980740615044044645922987796937/2045569467209209865393237673696728768102935811557029990969600000000000 Ha/e | -25751254967843750822585080464910745095109980740615044044645922987796937/170464122267434155449436472808060730675244650963085832580800000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R3.29115_q0_s2_none | -160945343549023471143760353206782556225616196334770885136970108217510777/12784809170057566320234831525489512332538865315757882896441600000000000 Ha/e | -160945343549023471143760353206782556225616196334770885136970108217510777/1065400764171463860019569293790792694378238776313156908036800000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R3.29379_q0_s2_none | -128907183542683815504147029533767554433057340570022746009495446338507549/10244297429626701030729002608433306430417644167062388245792000000000000 Ha/e | -128907183542683815504147029533767554433057340570022746009495446338507549/853691452468891752560750217369442202534803680588532353816000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R3.52453_q0_s2_none | -644460777091927944710013592354944817495868893852085394298285361722081/53076145432319830161624973383877614107468230661541070752000000000000 Ha/e | -644460777091927944710013592354944817495868893852085394298285361722081/4423012119359985846802081115323134508955685888461755896000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R3.52623_q0_s0_none | -2036115720701858184901391321112023065445516288934918849425271492807910427/167730732551775690843980526101665331521615755078732048654816000000000000 Ha/e | -2036115720701858184901391321112023065445516288934918849425271492807910427/13977561045981307570331710508472110960134646256561004054568000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2-R3.52623_q0_s2_none | -2036115720701858184901391321112023065445516288934918849425271492807910427/167730732551775690843980526101665331521615755078732048654816000000000000 Ha/e | -2036115720701858184901391321112023065445516288934918849425271492807910427/13977561045981307570331710508472110960134646256561004054568000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H2O2-quest_q0_s0_none | -3681379373405635012211679304234324340255204669182688286244444307021440407978083854293820361465329045411575181558771572324788072244772711290060501744818665389296127434001382961227/124309764329285922776601034886768723272281376914075462019731913977219519981138718178857901012390648217185724978122715607732606287461394463998507742927578194042564160000000000000 Ha/e | -3681379373405635012211679304234324340255204669182688286244444307021440407978083854293820361465329045411575181558771572324788072244772711290060501744818665389296127434001382961227/4143658810976197425886701162892290775742712563802515400657730465907317332704623939295263367079688273906190832604090520257753542915379815466616924764252606468085472000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H4-g1e449c_q0_s0_none | -38038215775481337256726742971235336618450333721671356439748944379895753864402115147/2100446082917170663788701387387572171013627257545027512978012983671296000000000000 Ha/e | -38038215775481337256726742971235336618450333721671356439748944379895753864402115147/131277880182323166486793836711723260688351703596564219561125811479456000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H4-g23ad13_q0_s0_none | -7607337489046076040109682684672649694537387547646329534765371393704952751460650383/420089216583434132757740277477514434202725451509005502595602596734259200000000000 Ha/e | -7607337489046076040109682684672649694537387547646329534765371393704952751460650383/26255576036464633297358767342344652137670340719312843912225162295891200000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H4-g3fefc6_q0_s0_augccpcv5z | -11628736589620932897705274834527361435703656191911/638533276135309323086268574612505088000000000000 Ha/e | -11628736589620932897705274834527361435703656191911/39908329758456832692891785913281568000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H4-g3fefc6_q0_s0_augccpcvqz | -11628736589620932897705274834527361435703656191911/638533276135309323086268574612505088000000000000 Ha/e | -11628736589620932897705274834527361435703656191911/39908329758456832692891785913281568000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H4-g3fefc6_q0_s0_none | -11628736589620932897705274834527361435703656191911/638533276135309323086268574612505088000000000000 Ha/e | -11628736589620932897705274834527361435703656191911/39908329758456832692891785913281568000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H4-g46673b_q0_s0_none | -38037057672337056893454062081138298569315676441096402944722585709042054490406094667/2100446082917170663788701387387572171013627257545027512978012983671296000000000000 Ha/e | -38037057672337056893454062081138298569315676441096402944722585709042054490406094667/131277880182323166486793836711723260688351703596564219561125811479456000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H4-g8ec7c6_q0_s0_none | -38037521308338165295396133441312105212551563614951772438349977902319570551925132939/2100446082917170663788701387387572171013627257545027512978012983671296000000000000 Ha/e | -38037521308338165295396133441312105212551563614951772438349977902319570551925132939/131277880182323166486793836711723260688351703596564219561125811479456000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H4-g9284b5_q0_s0_none | -38037976721943014628675780894888457119987521106674194275686006672554106295461288267/2100446082917170663788701387387572171013627257545027512978012983671296000000000000 Ha/e | -38037976721943014628675780894888457119987521106674194275686006672554106295461288267/131277880182323166486793836711723260688351703596564219561125811479456000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H4-gb537ba_q0_s0_none | -7607342581519054138228640908126053364532687595918610592880508966973169550597965007/420089216583434132757740277477514434202725451509005502595602596734259200000000000 Ha/e | -7607342581519054138228640908126053364532687595918610592880508966973169550597965007/26255576036464633297358767342344652137670340719312843912225162295891200000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H4-gc2381d_q0_s0_none | -38036585558856003442420703830874695364791202760264280866984633219450094089779850059/2100446082917170663788701387387572171013627257545027512978012983671296000000000000 Ha/e | -38036585558856003442420703830874695364791202760264280866984633219450094089779850059/131277880182323166486793836711723260688351703596564219561125811479456000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H4-gf241c7_q0_s0_none | -7607674121090628033215160223013772278429118997110930485440062529685979135330814927/420089216583434132757740277477514434202725451509005502595602596734259200000000000 Ha/e | -7607674121090628033215160223013772278429118997110930485440062529685979135330814927/26255576036464633297358767342344652137670340719312843912225162295891200000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H4-quest_q0_s0_none | -8388957102034378993863499684058916518875215995719990542975622609272685992283827814287/460335274898784101448697005929818275548268526103421167098089886259638784000000000000 Ha/e | -8388957102034378993863499684058916518875215995719990542975622609272685992283827814287/28770954681174006340543562870613642221766782881463822943630617891227424000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H4-w411_q0_s0_none | -27655794545074454859307913072972612676843449713948988217789696859210538507392219716400524493148532467/1517840596779823306240521683528052190899968870789266370507834113369226565597089391503872000000000000 Ha/e | -27655794545074454859307913072972612676843449713948988217789696859210538507392219716400524493148532467/94865037298738956640032605220503261931248054424329148156739632085576660349818086968992000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H5-bh76c2h5_q0_s1_none | -21433734176239253990297325027133835877296591871150271203917357259717881/1164546372624187902701038333394891613460458654255041484512000000000000 Ha/e | -21433734176239253990297325027133835877296591871150271203917357259717881/68502727801422817805943431376170094909438744367943616736000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H5-bh76c2h5ts_q0_s1_none | -5498977032174964619081302054320893596449377579556868073212253598521845874378997873/282017542652238667266993716560549567006248746618987344922187367953785600000000000 Ha/e | -5498977032174964619081302054320893596449377579556868073212253598521845874378997873/16589267214837568662764336268267621588602867448175726171893374585516800000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H6-bbmep00_q0_s0_none | -2036406581077639450615542604083922990438680024432396788108203144395949917419848482373489267222659126822728130825874843/106267420772974484471946826237577112552030407609056112985901071332812949389050478816910202313153087965504000000000000 Ha/e | -2036406581077639450615542604083922990438680024432396788108203144395949917419848482373489267222659126822728130825874843/5903745598498582470663712568754284030668355978280895165883392851822941632725026600939455684064060442528000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H6-bbmep01_q0_s0_none | -317376925516569761542641566803450459282263567275949930312404676136806571857598519719017021953183807203543470172497513209056997823106156115649900124375968265285676586839808889/16619412679666810498729916623367285205691702034719797076371698358374100346941880614910454759577154756184601027693946499349792435790943367437273814075659443390912000000000000 Ha/e | -2856392329649127853883774101231054133540372105483549372811642085231259146718386677471153197578654264831891231552477618881512980407955405040849101119383714387571089281558280001/8309706339833405249364958311683642602845851017359898538185849179187050173470940307455227379788577378092300513846973249674896217895471683718636907037829721695456000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H6-bbmep02_q0_s0_none | -2022259381663365157254419246012756828957192653845182898098940007272448644832937801710015133036091958428166116223354491278096960220455070790216617687494336065865805646059881/106158921343459100975023219086961375337841968189265333847803081950436105460470081465336260428204509807401093275773075974044197171086241575943861559598697897408000000000000 Ha/e | -2022259381663365157254419246012756828957192653845182898098940007272448644832937801710015133036091958428166116223354491278096960220455070790216617687494336065865805646059881/5897717852414394498612401060386743074324553788292518547100171219468672525581671192518681134900250544855616293098504220780233176171457865330214531088816549856000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H6-bbmep03_q0_s0_none | -988255739087616894707975091723248576638213241764425367962601773844335523159875632501678265615601606229202731874481469220603533039775944647714309886594111479751547962351/51670004684592906043128270974421760342316693678403758417268143672710842466053850639771202258371535322244991258258221128020064519078305994029796816550605888000000000000 Ha/e | -988255739087616894707975091723248576638213241764425367962601773844335523159875632501678265615601606229202731874481469220603533039775944647714309886594111479751547962351/2870555815810717002396015054134542241239816315466875467626007981817269025891880591098400125465085295680277292125456729334448028837683666334988712030589216000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H6-bbmep04_q0_s0_none | -444079637169135878934540964703791592247704204036542180594981666239647799357998439845482338727024450728522789367335725957508390108934390233124214212082865086795261/22915979742960848771310429588023447714096686977014769414933067628823118680118019422248513084908161886215789430421798233667854361973080402843128549568000000000000 Ha/e | -444079637169135878934540964703791592247704204036542180594981666239647799357998439845482338727024450728522789367335725957508390108934390233124214212082865086795261/1273109985720047153961690532667969317449815943167487189718503757156839926673223301236028504717120104789766079467877679648214131220726689046840474976000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H6-bbmep05_q0_s0_none | -373397175771638040320734780732544845051639307276998624877886134627884847305879100556372233199353315370003958259894129759493246513994474275052471152310884808699722531901699429/18734625918588799266437550395628923551421955661373231813081757545435708178418276735240412331429765489397204888352011219275989238519097045956312294621531615284928000000000000 Ha/e | -373397175771638040320734780732544845051639307276998624877886134627884847305879100556372233199353315370003958259894129759493246513994474275052471152310884808699722531901699429/1040812551032711070357641688646051308412330870076290656282319863635317121023237596402245129523875860522066938241778401070888291028838724775350683034529534182496000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H6-bbmep06_q0_s0_none | -175345808428583221345390666830788370615035339613811716460146084557570701149847163255281188380522206182156953867123574653467323010067677009508084592742858660902633481007564296987/8734921256856260696611730640669801442226265619598157304535232714813122293536696240116049360818407737846628952444285101725381207456513916621186641890673311384799552000000000000 Ha/e | -175345808428583221345390666830788370615035339613811716460146084557570701149847163255281188380522206182156953867123574653467323010067677009508084592742858660902633481007564296987/485273403158681149811762813370544524568125867755453183585290706378506794085372013339780520045467096547034941802460283429187844858695217590065924549481850632488864000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H6-bbmep07_q0_s0_none | -14871737668740311393075392314386058309398300098254391301224427052065833955246112648659278186540588724140419125964059903594412600567130701350733157101265128250847386062776272179978221/723009133911222683814158668413635071155938069068987719546812653242452834221282095882606824479161035445623157656037688156086051369168861969902666930696067486864111352512000000000000 Ha/e | -14871737668740311393075392314386058309398300098254391301224427052065833955246112648659278186540588724140419125964059903594412600567130701350733157101265128250847386062776272179978221/40167174106179037989675481578535281730885448281610428863711814069025157456737894215700379137731168635867953203113204897560336187176047887216814829483114860381339519584000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H6-bbmep08_q0_s0_none | -3681245260452104535607870306743526979013879392141092752175024852934348656830167609414344997047484715729490352839823177381591477045218888578820496537658691010049873042647485813/171415911177950366620075751849741412095108321210480508888895425335869363881118103664145541650240582907218659807856513403468552023018344698101897303329708053047065600000000000 Ha/e | -11043735781356313606823610920230580937041638176423278256525074558803045970490502828243034991142454147188471058519469532144774431135656665736461489612976073030149619127942457439/28569318529658394436679291974956902015851386868413418148149237555978227313519683944024256941706763817869776634642752233911425337169724116350316217221618008841177600000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H6-bbmep09_q0_s0_none | -236541136645013984768700782465159459529695825488356421400043540250660247181311903305713658689860792216029416700881107819657166968181528895355029357288102741237764904606297289899/11387643308422604709985841441689583007199477893412081451139481041131482637295183957070257132486512859618686201576962085736286654646176496575180105111875485285606016000000000000 Ha/e | -236541136645013984768700782465159459529695825488356421400043540250660247181311903305713658689860792216029416700881107819657166968181528895355029357288102741237764904606297289899/632646850467922483888102302316087944844415438522893413952193391173971257627510219837236507360361825534371455643164560318682591924787583143065561395104193626978112000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H6-bbmep10_q0_s0_none | -13866791259279354443927159653444174656045237612110321312617390439670490350232500755151223699481070036042709878086212071838397983451383866417099760325275898903569047510968393/670472928418316085328921650722325107389676017470564318788134629754458057333178379067057648962530694845013131112016748081227451901542762878914178859142957752396800000000000 Ha/e | -13866791259279354443927159653444174656045237612110321312617390439670490350232500755151223699481070036042709878086212071838397983451383866417099760325275898903569047510968393/37248496023239782518273425040129172632759778748364684377118590541914336518509909948169869386807260824722951728445374893401525105641264604384121047730164319577600000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H6-bbmep11_q0_s0_none | -126016107013638548856603464082273906089554697094924577664517524925257909898580480138554222329060693249161899111009604030944817789219490520186278860072882202656657/6087726380825040461772961251994227861811745426746512876143152552193003843126566104398059209334885886529870165379512108528174692154665643717387763584000000000000 Ha/e | -126016107013638548856603464082273906089554697094924577664517524925257909898580480138554222329060693249161899111009604030944817789219490520186278860072882202656657/338207021156946692320720069555234881211763634819250715341286252899611324618142561355447733851938104807215009187750672696009705119703646873188209088000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H6-bbmep12_q0_s0_none | -1678099192914860255269060551379375662466397629459668330725138077005497966191367458335303472429108311012197873918857383294671635517316267735253378483580963407169897388989/81615406117024843385082008344383376597669658482842727757060047134589011443529174057263935780485824311232208049802023717490478855629138699482635893281106304000000000000 Ha/e | -1678099192914860255269060551379375662466397629459668330725138077005497966191367458335303472429108311012197873918857383294671635517316267735253378483580963407169897388989/4534189228723602410282333796910187588759425471269040430947780396366056191307176336514663098915879128401789336100112428749471047534952149971257549626728128000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H6-bbmep13_q0_s0_none | -41324761157315002867979562224141657215413148033129678256396727815926325666762093806667043331521317594759330332143940724481480468258515162656270243290228109658767730257147/2020619025652877458419509914470578132790079953082115488016531129844173126446671347422103823972606105577087915529652447853974764135094634325806156751952263808000000000000 Ha/e | -41324761157315002867979562224141657215413148033129678256396727815926325666762093806667043331521317594759330332143940724481480468258515162656270243290228109658767730257147/112256612536270969912194995248365451821671108504561971556473951658009618135926185967894656887367005865393773084980691547443042451949701906989230930664014656000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H6-bbmep14_q0_s0_none | -65024217461862251330026756657185426642572975868087838002233993830384234428754828917152654550058592556053064286329581950530475014446480060482361376699701129870107999094441847257/3195177623651332909914414580013124419759443452461194728563645344766382172766851554583986119495692152044436940767710323580350408131970678717486491862497798275269656698880000000 Ha/e | -195072652385586753990080269971556279927718927604263514006701981491152703286264486751457963650175777668159192858988745851591425043339440181447084130099103389610323997283325541771/532529603941888818319069096668854069959907242076865788093940890794397028794475259097331019915948692007406156794618387263391734688661779786247748643749633045878276116480000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H6-bbmep15_q0_s0_none | -8202819621030309094853900429665593725484377277630174100010528855925908217798711116910494658653341389522437973694418545659665079194341049788121036098814064786521/404295636397828468084887091879441535613945694649626238519402778511307800577383438998072299192662322128086184476407524294742796987046918612776860544000000000000 Ha/e | -24608458863090927284561701288996781176453131832890522300031586567777724653396133350731483975960024168567313921083255636978995237583023149364363108296442194359563/67382606066304744680814515313240255935657615774937706419900463085217966762897239833012049865443720354681030746067920715790466164507819768796143424000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H6-bbmep16_q0_s0_none | -150026774367304051228231598521636414065854567687621715353553529313797586865470163120679321674415897247992386621337675433701243585266474229972540386186111256634446417947411156196462871/7422488227509737268217329781635820513058017285861528936214595588775918396140749830831764113197048234475790951050960555019397401638620780515706538354796482104366933150848000000000000 Ha/e | -150026774367304051228231598521636414065854567687621715353553529313797586865470163120679321674415897247992386621337675433701243585266474229972540386186111256634446417947411156196462871/412360457083874292678740543424212250725445404770084940900810866043106577563374990601764672955391568581988386169497808612188744535478932250872585464155360116909274063936000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H6-bbmep17_q0_s0_none | -24680004408311345815352017236467017098254663360622047704998208144768810367099909099625262300797092562600714058335667959069370313178467718701310893706791323641661134083952985049347/1224478393515478241955255473199099890520078099029830268961663473242753102825313064748748185006060777435872134324959306210062283739959726851086787905896466683968521856000000000000 Ha/e | -24680004408311345815352017236467017098254663360622047704998208144768810367099909099625262300797092562600714058335667959069370313178467718701310893706791323641661134083952985049347/68026577417526568997514192955505549473337672168323903831203526291264061268072948041597121389225598746437340795831072567225682429997762602838154883660914815776028992000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H6-bbmep18_q0_s0_none | -656317935150034132595849002618289461332464562859039193906550415475490566270756313555798138478080759469088353825908860988849532195666245330386079200142543877083091036805968508087723/32595326979693847879407096759668449503993111824675827393180455618388859608270035833437613654006692628152368023031545098710475930370080118108528810488236368801592989107200000000000 Ha/e | -656317935150034132595849002618289461332464562859039193906550415475490566270756313555798138478080759469088353825908860988849532195666245330386079200142543877083091036805968508087723/1810851498871880437744838708870469416888506212481990410732247534354936644903890879635422980778149590452909334612863616595026440576115562117140489471568687155644054950400000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H6-bbmep19_q0_s0_none | -27878830096065026631346995896393445553051320306123452161499607808206349260286028377125546132094847915419235656171469667580700900086450268153411153896192629007999448514429847996935761503/1387114597083715397547292987873450526149073008744888679698738669966608699231664424906145969977104258879440210634136013861399158887445043173943404935357749835937774784465024000000000000 Ha/e | -27878830096065026631346995896393445553051320306123452161499607808206349260286028377125546132094847915419235656171469667580700900086450268153411153896192629007999448514429847996935761503/77061922060206410974849610437413918119392944930271593316596592775922705512870245828119220554283569937746678368563111881188842160413613509663522496408763879774320821359168000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H7N-bh76rkt19_q0_s2_none | -257484042274275663352626194986272293774930700874811147688044825073820317390755131913475159334375130339771730865715699993615567931595784570759637198750671/8512776976686122421898698627421526871591226032819324783495418051828117234561410479816408348633050234213367914856698789845080494170871949952000000000000 Ha/e | -257484042274275663352626194986272293774930700874811147688044825073820317390755131913475159334375130339771730865715699993615567931595784570759637198750671/327414499103312400842257639516212571984277924339204799365208386608773739790823479992938782639732701315898765956026876532503095929648921152000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C2H8-s22n8_q0_s0_none | -7976831284758699603829609040851828787659339640342603736068286037869424523819726771714851013671/484627640625615491564051145477004931450158353822813673790677080604523030044480140000000000000 Ha/e | -7976831284758699603829609040851828787659339640342603736068286037869424523819726771714851013671/24231382031280774578202557273850246572507917691140683689533854030226151502224007000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C4H6-g7e886a_q0_s0_augccpcvqz | -1055145835660656675479844017178306766461944919114256665286743478481/29632569814425281464957275865593169825051019047256640000000000000 Ha/e | -1055145835660656675479844017178306766461944919114256665286743478481/987752327147509382165242528853105660835033968241888000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C4H6-g7e886a_q0_s0_none | -1055145835660656675479844017178306766461944919114256665286743478481/29632569814425281464957275865593169825051019047256640000000000000 Ha/e | -1055145835660656675479844017178306766461944919114256665286743478481/987752327147509382165242528853105660835033968241888000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C4H6-quest_q0_s0_none | -6517154335654979410933085042080192716284932510592682929757657092968470418419219383469120003920336851053408957276859924794551278638243856285438781749667637824504328594020463692054709962855198949596388947321067811156672251907678632017828389357994839904135172186445481823398351/237664197783908305910192459385308432722318671194704034120577827330139962425739125139742934944472613176900590240630142423351266878714631710188667307566156215213423171520110731165632400532876141678917016952301594232181755811341415509749741780412629262778337003840000000000000 Ha/e | -6517154335654979410933085042080192716284932510592682929757657092968470418419219383469120003920336851053408957276859924794551278638243856285438781749667637824504328594020463692054709962855198949596388947321067811156672251907678632017828389357994839904135172186445481823398351/7922139926130276863673081979510281090743955706490134470685927577671332080857970837991431164815753772563353008021004747445042229290487723672955576918871873840447439050670357705521080017762538055963900565076719807739391860378047183658324726013754308759277900128000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/C4H6-s22n16_q0_s0_none | -2052575348010479661097783074154286413555661507340099007701025001522041772797603197351662712926160777349949841358650511531222089101/73936680112540177359165828220845003773527334986616368251334073776807100032346005497990271339912239606213504636637845000000000000 Ha/e | -2052575348010479661097783074154286413555661507340099007701025001522041772797603197351662712926160777349949841358650511531222089101/2464556003751339245305527607361500125784244499553878941711135792560236667744866849933009044663741320207116821221261500000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH-R2.13713_q1_s0_none | -159197626920427123898010937280420001733/16886840319665102103198336000000000000 Ha/e | -159197626920427123898010937280420001733/2814473386610850350533056000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH2O-quest_q0_s0_none | -510778651560211642895932449826927482955842446625851364569850867496958111176753457107/25188715047717416111787725501091349939640518221758277265746808373242368000000000000 Ha/e | -510778651560211642895932449826927482955842446625851364569850867496958111176753457107/1574294690482338506986732843818209371227532388859892329109175523327648000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH3F2-bh76fch3fcomp_q-1_s0_none | -292716135453400698133637570956470816988252212921964651307946052059948128161195788885049263213783358771906243/12255339263157577822749657797817944849315310284796653978943518968218613275015180411697170902169600000000000 Ha/e | -292716135453400698133637570956470816988252212921964651307946052059948128161195788885049263213783358771906243/437690687969913493669630635636355173189832510171309070676554248864950474107685014703470389363200000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH3F2-bh76fch3fts_q-1_s0_none | -563683218152241092045217513897255676984781536099621638219966236694209715280667252801645761524788011094261894916602815575442479128076367642164169/24979301413253113566010546787694224707647696640701407375741813977303335653043458098458847582212913475522122886282559529669060032768000000000000 Ha/e | -563683218152241092045217513897255676984781536099621638219966236694209715280667252801645761524788011094261894916602815575442479128076367642164169/892117907616182627357519528131936596701703451453621691990779070617976273322980646373530270793318338411504388795805697488180715456000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep00_q0_s0_none | -1194049668061489980374527911550698050305242505158625403828174052263418994511183463839255525809774029013398276273492708324710084031424774980364861217065277885697954627303399734830468875855348303349994924036481451463/40468833327168539276075475324937664190460990400936375740110514757666833005723316059005592516875028766357551562670047255860748835027442855376191129611774370577190982296076210620863615420818646871609856000000000000 Ha/e | -1194049668061489980374527911550698050305242505158625403828174052263418994511183463839255525809774029013398276273492708324710084031424774980364861217065277885697954627303399734830468875855348303349994924036481451463/1686201388632022469836478138539069341269207933372348989171271448236118041905138169125233021536459531931564648444585302327531201459476785640674630400490598774049624262336508775869317309200776952983744000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep01_q0_s0_none | -255002424381600133566978770564902238990082823675522296014659708429781504450811367734985965753174813243378366598443264409887585033326361982192511/8518599912207791311629940458715670637454699563583879838790045090579719569582877482090988623005886889605468558644560884505545434624000000000000 Ha/e | -255002424381600133566978770564902238990082823675522296014659708429781504450811367734985965753174813243378366598443264409887585033326361982192511/354941663008657971317914185779819609893945815149328326616251878774154982065953228420457859291911953733561189943523370187731059776000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep02_q0_s0_none | -565045396272304251122359591920741742369183436334266694419707427035323329905473957575614660006831444218417057191888245357595365590831699427879936562213/19195538017960523395130800485092343820599267830451946903984501465311175715338707298503221807830756625090604308509224922375612920771297792000000000000 Ha/e | -565045396272304251122359591920741742369183436334266694419707427035323329905473957575614660006831444218417057191888245357595365590831699427879936562213/799814084081688474797116686878847659191636159602164454332687561054632321472446137437634241992948192712108512854551038432317205032137408000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep03_q0_s0_none | -455503432957832378162867343869077380671455524021775113109889155982211185881386158703993050226062541597271297099042999242035492072166663947533363/15681407993020757447796027583074464247236763853765651793464654192893646918500075017485338216862479928234344491376423803950292676096000000000000 Ha/e | -455503432957832378162867343869077380671455524021775113109889155982211185881386158703993050226062541597271297099042999242035492072166663947533363/653391999709198226991501149294769343634865160573568824727693924703901954937503125728555759035936663676431020474017658497928861504000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep04_q0_s0_none | -21212710173628174597910213249963468538185463730912424097542278816192766754696310034642314114360867627320882060539405742334676853667823/733762974360685183155741418142027169594857111344315572673938885538265269137394708043436761392055022926627917324285590466560000000000 Ha/e | -21212710173628174597910213249963468538185463730912424097542278816192766754696310034642314114360867627320882060539405742334676853667823/30573457265028549298155892422584465399785712972679815528080786897427719547391446168476531724668959288609496555178566269440000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep05_q0_s0_none | -489533706684800917532560185265763305040569335284618401526320974068539362870913577701332040553787434886427538340033104133101837866430049595092737/16682576261176164099521413019346585248049874928811314653755188162203605565917958874415952723222103620350416899678437059653702851072000000000000 Ha/e | -489533706684800917532560185265763305040569335284618401526320974068539362870913577701332040553787434886427538340033104133101837866430049595092737/695107344215673504146725542472774385335411455367138110573132840091816898579914953100664696800920984181267370819934877485570952128000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep06_q0_s0_none | -1695252663509313154133580858355183360509099194662338016069991921605171383860914352228683629993110436182870619893926976042468328945676697503/54675693378421233020170923481584999778929661269368878302342146606123053035915219957327658143414294951173162790684844278523392000000000000 Ha/e | -1695252663509313154133580858355183360509099194662338016069991921605171383860914352228683629993110436182870619893926976042468328945676697503/2278153890767551375840455145066041657455402552890369929264256108588460543163134164888652422642262289632215116278535178271808000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep07_q0_s0_none | -17835873696347014244258934240880846985195162557452656149671241914832160005662732650717182031954170690697879950474241824261824584034861380075603361094069434682121624113314822323095363158618571672537131001479594228498832891024651/580035874005860127946996622315424120743561402881514289064324836677209273894924547551871262405340255260558279947982909774201788205164836025671589174111572355445634683600152484475089746238102217898702621799751561344000000000000 Ha/e | -17835873696347014244258934240880846985195162557452656149671241914832160005662732650717182031954170690697879950474241824261824584034861380075603361094069434682121624113314822323095363158618571672537131001479594228498832891024651/24168161416910838664458192596476005030981725120063095377680201528217053078955189481327969266889177302523261664499287907258407841881868167736316215587982181476901445150006353519795406093254259079112609241656315056000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep08_q0_s0_none | -179319342955730291257022560156767462973168835442917053912515502121381715823330106496288172464522829848065442203081125708926497845868271297595320596983157222959833904154376016582625156921338611518860544312777769063824210003817491/5620407541295903717529862969979510629296367845041887694131649491874538625412472370865137490887357570377882980266891616347742983791624628704338661549255873298264636776834170283906775620661732587700863737200285800576000000000000 Ha/e | -179319342955730291257022560156767462973168835442917053912515502121381715823330106496288172464522829848065442203081125708926497845868271297595320596983157222959833904154376016582625156921338611518860544312777769063824210003817491/234183647553995988230410957082479609554015326876745320588818728828105776058853015452714062120306565432411790844453817347822624324651026196014110897885661387427693199034757095162782317527572191154202655716678575024000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep09_q0_s0_none | -232458059175997299658317100056513893904668021754684621479111992716510771124312400325363115697827694722393786696411046734351284012318222047498621606484132551287301590380381609989661185087214921338978153631786496274203508904013/7398795563971597051836644486338889259068710251111641056977681865547518413064516705566990965765594522203876038467024250564197528354520767651613244738686540537944302727942577716068730310183947672038124009069987328000000000000 Ha/e | -232458059175997299658317100056513893904668021754684621479111992716510771124312400325363115697827694722393786696411046734351284012318222047498621606484132551287301590380381609989661185087214921338978153631786496274203508904013/308283148498816543826526853597453719127862927129651710707403411064479933877688196065291290240233105091828168269459343773508230348105031985483885197445272522414345946997607404836197096257664486334921833711249472000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep10_q0_s0_none | -3285554098127292480810350076622644502436468440252452533840055100265133968388754868213254324012167807942591709122298186725380637461648096362389153561769/99907592753220568250430352441240322543879270888430064107292958767191487824479689355338911924060441523774110616660041853481150541062527488000000000000 Ha/e | -3285554098127292480810350076622644502436468440252452533840055100265133968388754868213254324012167807942591709122298186725380637461648096362389153561769/4162816364717523677101264685051680105994969620351252671137206615299645326019987056472454663502518396823921275694168410561714605877605312000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep11_q0_s0_none | -2773555379197635587715556885883054364792221575092607054024176690924375193798374495023592432972748827934588987872446441664564941859380457390175625819/85137698927655354743107160290251109153756587571696943869286493466229460985689722094304674043542065804302892935388839284224249451597312000000000000 Ha/e | -2773555379197635587715556885883054364792221575092607054024176690924375193798374495023592432972748827934588987872446441664564941859380457390175625819/3547404121985639780962798345427129548073191148820705994553603894426227541070405087262694751814252741845953872307868303509343727149888000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep12_q0_s0_none | -1386397851859995632242692781231998565426174272697085379442513314223517027741235956864751488731020614132579409940585963749699406349492291050213745249/42783406911686100370696239821960985059333966586836097236601572865846127754619318364088052453437364489086322111714690647504104740850176000000000000 Ha/e | -1386397851859995632242692781231998565426174272697085379442513314223517027741235956864751488731020614132579409940585963749699406349492291050213745249/1782641954653587515445676659248374377472248607784837384858398869410255323109138265170335518893223520378596754654778776979337697535424000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep13_q0_s0_none | -5173290501961186146340368490905820429422717548002495588763650353994568482415757022106561391096160626192694488926293208365086867821750633210277290837537/160569422674906370113818110074048608210861589199170048531985804765648401274555351310811935003292342698297728709640899833413888332226850918400000000000 Ha/e | -5173290501961186146340368490905820429422717548002495588763650353994568482415757022106561391096160626192694488926293208365086867821750633210277290837537/6690392611454432088075754586418692008785899549965418688832741865235350053106472971283830625137180945762405362901704159725578680509452121600000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep14_q0_s0_none | -1979716047503326627586443404873396853959039297105165555615462386427560312447941239920584924546335297253561216368943620318924509547548117948092072577449/61574490829083668398921001743357284840051445042053382204504228805830971943465731359086518012472703831129177941221671570314805077170706944000000000000 Ha/e | -1979716047503326627586443404873396853959039297105165555615462386427560312447941239920584924546335297253561216368943620318924509547548117948092072577449/2565603784545152849955041739306553535002143543418890925187676200242957164311072139961938250519695992963715747550902982096450211548779456000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep15_q0_s0_none | -92288144535010622791166856408866181292707615119074752845690037993682506044213974025930199005554083878410639447206833622406835893488263660266914729050156564117684859332191886734380188800974677767955073235184383837/2885287157723103854624738537298258713911829973119428249716906209955873352356215757388478122768186417208446986468528394302300667604180715846941233172628632424046807054139459767474756683102607978538496000000000000 Ha/e | -92288144535010622791166856408866181292707615119074752845690037993682506044213974025930199005554083878410639447206833622406835893488263660266914729050156564117684859332191886734380188800974677767955073235184383837/120220298238462660609364105720760779746326248879976177071537758748161389681508989891186588448674434050351957769522016429262527816840863160289218048859526351001950293922477490311448195129275332439104000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep16_q0_s0_none | -176300468601408449787012988225256569517405962334623137339334605113044998139302884165044258335174261744415525844928531983683004335978930450840264107196912462603717697367565587931584079784762532437008956595657620200759/5738874179410975603696506391022517118583311074236533835819402574640505156980453051766541726833924077864967872100659108414632130169073551272440924180324435816447863320202547478399820612606478897308431872000000000000 Ha/e | -176300468601408449787012988225256569517405962334623137339334605113044998139302884165044258335174261744415525844928531983683004335978930450840264107196912462603717697367565587931584079784762532437008956595657620200759/239119757475457316820687766292604879940971294759855576492475107276687714874185543823605905284746836577706994670860796183943005423711397969685038507513518159018660971675106144933325858858603287387851328000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep17_q0_s0_none | -874414769301265485403707678397103319959505724756079380382379880568565568440742729557795132945193733545830650168761456654754111373288370024805374025302510772331593364373/28439244094161443992109241470730957570450023872039875325215381420603396040559886678996453293769236425356885608274990792768911642504073052556944319997264384000000000000 Ha/e | -874414769301265485403707678397103319959505724756079380382379880568565568440742729557795132945193733545830650168761456654754111373288370024805374025302510772331593364373/1184968503923393499671218394613789898768750994668328138550640892525141501689995278291518887240384851056536900344791283032037985104336377189872679999886016000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep18_q0_s0_none | -175439654267428861913728326933907185606012201023974481270714901803071386413476107662229730544250018793407996237012710133265728848021842788832696973/5720483543539472948410159231776127762755185317849900508804365532555098816212497460740010269569221810965724932340424190395123865965056000000000000 Ha/e | -175439654267428861913728326933907185606012201023974481270714901803071386413476107662229730544250018793407996237012710133265728848021842788832696973/238353480980811372850423301324005323448132721577079187866848563856462450675520727530833761232050908790238538847517674599796827748544000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH3NO-bbmep19_q0_s0_none | -3389791442334989448353747931818843526551187223840457061539215493595878175714283488589713582980291352700283347309407343883345946478644627883563890809/111485528424995116576697721694945840669263923132866920751256135256913601785729316573477651227412754662887953178444459562294736506079744000000000000 Ha/e | -3389791442334989448353747931818843526551187223840457061539215493595878175714283488589713582980291352700283347309407343883345946478644627883563890809/4645230351041463190695738403956076694552663463869455031302338969038066741072054857228235467808864777620331382435185815095614021086656000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH3NO-quest_q0_s0_none | -1069951112130293645236376985341094834304252139547739359457679475518222276229526256961875527085882465892786391853066693935980813657551/37509719881755113506715782670945460191033140062865404707932091373023236610565375904060249158632256154640536609826244096000000000000 Ha/e | -1069951112130293645236376985341094834304252139547739359457679475518222276229526256961875527085882465892786391853066693935980813657551/1562904995073129729446490944622727507959714169286058529497170473875968192106890662669177048276344006443355692076093504000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH4-g622e3f_q0_s0_augccpcv5z | -14015799104416125461287892237209353811807/1096011221044930696772314620000000000000 Ha/e | -14015799104416125461287892237209353811807/109601122104493069677231462000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH4-g622e3f_q0_s0_augccpcvqz | -14015799104416125461287892237209353811807/1096011221044930696772314620000000000000 Ha/e | -14015799104416125461287892237209353811807/109601122104493069677231462000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH4-g622e3f_q0_s0_none | -14015799104416125461287892237209353811807/1096011221044930696772314620000000000000 Ha/e | -14015799104416125461287892237209353811807/109601122104493069677231462000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH5N-bh76rkt18_q0_s2_none | -20791630317379976046782751089365810573586811710928619292541752976511252283564229482323346957/1173087652538391184064027194944352589028808827244720752237858433724563275946368000000000000 Ha/e | -20791630317379976046782751089365810573586811710928619292541752976511252283564229482323346957/65171536252132843559112621941352921612711601513595597346547690762475737552576000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH5N-gbc120a_q0_s0_augccpcvqz | -503669334138773391322473853915476822155039497064236095469822057863907595747381427115757994496868965649182134892317240907/25329139050208634329189499860686124416341547201000023963122872505470476497837182032152517571052171364304192000000000000 Ha/e | -503669334138773391322473853915476822155039497064236095469822057863907595747381427115757994496868965649182134892317240907/1407174391678257462732749992260340245352308177833334664617937361415026472102065668452917642836231742461344000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CH5N-gbc120a_q0_s0_none | -503669334138773391322473853915476822155039497064236095469822057863907595747381427115757994496868965649182134892317240907/25329139050208634329189499860686124416341547201000023963122872505470476497837182032152517571052171364304192000000000000 Ha/e | -503669334138773391322473853915476822155039497064236095469822057863907595747381427115757994496868965649182134892317240907/1407174391678257462732749992260340245352308177833334664617937361415026472102065668452917642836231742461344000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CHF-quest_q0_s0_none | -1112122270362195742757299506557654571699989577555451275876135824827791484522653466271048917/53933949289596838219653863310004923262273674026139326259679050586548696272117760000000000 Ha/e | -1112122270362195742757299506557654571699989577555451275876135824827791484522653466271048917/3370871830599802388728366456875307703892104626633707891229940661659293517007360000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CHN-bh76hcn_q0_s0_none | -1673704762166585109316921009742808441775538541766433177613731/91030933199492599867248080035959633098217438996000000000000 Ha/e | -1673704762166585109316921009742808441775538541766433177613731/6502209514249471419089148573997116649872674214000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CHN-bh76hcnts_q0_s0_none | -3672025994149804952416211150090667412830096986074705976237/180235691220868358289769339870950138520754508000000000000 Ha/e | -3672025994149804952416211150090667412830096986074705976237/12873977944347739877840667133639295608625322000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CHN-bh76hnc_q0_s0_none | -5378749026054218173025007544955695308866196565161119/289629972308737623812436072573799841766400000000000 Ha/e | -5378749026054218173025007544955695308866196565161119/20687855164909830272316862326699988697600000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CLiN-licn0_q0_s0_none | -1222144603798052477096790742994256685116454115815966786939440656004581777146285795263494131964201445863/67296824443409727853745276112306410637752581580058875055246556549383293691429353009441024000000000000 Ha/e | -1222144603798052477096790742994256685116454115815966786939440656004581777146285795263494131964201445863/4206051527713107990859079757019150664859536348753679690952909784336455855714334563090064000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CLiN-licn1_q0_s0_none | -239354688151603803139386536186783610998946738111518036706072248299596819173932924359977274700029450181/13238928814601709348369173453852465003543507296241484434275720810761257363762535790193408000000000000 Ha/e | -239354688151603803139386536186783610998946738111518036706072248299596819173932924359977274700029450181/827433050912606834273073340865779062721469206015092777142232550672578585235158486887088000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CLiN-licn2_q0_s0_none | -1019861638970022748084133804822184196427334779258203109466382866409250886177816016886746244634619252627/56638354006267098507120515740275570579855998406780539725287307467640874729865194175466752000000000000 Ha/e | -1019861638970022748084133804822184196427334779258203109466382866409250886177816016886746244634619252627/3539897125391693656695032233767223161240999900423783732830456716727554670616574635966672000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CLiN-licn3_q0_s0_none | -23973207380053928074660667675674003723071485842142316752017937697603165537159251773179462938529122480417/1340795240960430969120250259930048033903551578424479484692717786440504018099431166176165632000000000000 Ha/e | -23973207380053928074660667675674003723071485842142316752017937697603165537159251773179462938529122480417/83799702560026935570015641245628002118971973651529967793294861652531501131214447886010352000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CLiN-licn4_q0_s0_none | -19242547123420016843032954622939319301830464497098731232429640238723628518579478512946676861327143/1082636933076889415087950759607352290175189109920078523131535304149799262530398218496000000000000 Ha/e | -19242547123420016843032954622939319301830464497098731232429640238723628518579478512946676861327143/67664808317305588442996922475459518135949319370004907695720956509362453908149888656000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CO-R2.14209_q0_s0_none | -1463817444197094790334649593508877110286121480513582056087188157982356151/74674382449475361213989368322381556194715601736833384134016000000000000 Ha/e | -1463817444197094790334649593508877110286121480513582056087188157982356151/5333884460676811515284954880170111156765400124059527438144000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CO-R2.173_q0_s0_augccpcv5z | -954810387006024631799052835612250157108486639239/49180910793676792134572711032978816000000000000 Ha/e | -954810387006024631799052835612250157108486639239/3512922199548342295326622216641344000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CO-R2.173_q0_s0_augccpcvqz | -954810387006024631799052835612250157108486639239/49180910793676792134572711032978816000000000000 Ha/e | -954810387006024631799052835612250157108486639239/3512922199548342295326622216641344000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/CO-R2.173_q0_s0_none | -954810387006024631799052835612250157108486639239/49180910793676792134572711032978816000000000000 Ha/e | -954810387006024631799052835612250157108486639239/3512922199548342295326622216641344000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/ClH-R2.40864_q0_s0_none | -997503893082434237282406105335307233719/32341314719358610724428956000000000000 Ha/e | -997503893082434237282406105335307233719/1796739706631033929134942000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/F2-R2.66999_q0_s0_none | -22001434505016817073385868021410835136827770454708475517716091530382097/997748170439177561772301687800430767279229736462979681216000000000000 Ha/e | -22001434505016817073385868021410835136827770454708475517716091530382097/55430453913287642320683427100023931515512763136832204512000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/FH-R1.73055_q0_s0_none | -14918790115955369351682867776795024445517/1096011221044930696772314620000000000000 Ha/e | -14918790115955369351682867776795024445517/109601122104493069677231462000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/FH-R1.7325_q0_s0_none | -14919431154740116419396189366950652158197/1096011221044930696772314620000000000000 Ha/e | -14919431154740116419396189366950652158197/109601122104493069677231462000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/FH2-bh76hfhts_q0_s1_none | -10118471118031358037165269520119309832271/661904815846742460011515496000000000000 Ha/e | -10118471118031358037165269520119309832271/60173165076976587273774136000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/H2O-cccbdbexp_q0_s0_none | -14481604121786070009855879431630565913639/1096011221044930696772314620000000000000 Ha/e | -14481604121786070009855879431630565913639/109601122104493069677231462000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/H2O-g1d3d4c_q0_s0_none | -14483023779982808106572982490428595438003/1096011221044930696772314620000000000000 Ha/e | -14483023779982808106572982490428595438003/109601122104493069677231462000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/H2O-ge8915f_q0_s0_none | -579240287121783363843810446502195657883/43840448841797227870892584800000000000 Ha/e | -579240287121783363843810446502195657883/4384044884179722787089258480000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/H2O-ge8915f_q0_s0_roosaugdzano | -579240287121783363843810446502195657883/43840448841797227870892584800000000000 Ha/e | -579240287121783363843810446502195657883/4384044884179722787089258480000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/H2O-quest_q0_s0_none | -14483023824156444359567869293139963882483/1096011221044930696772314620000000000000 Ha/e | -14483023824156444359567869293139963882483/109601122104493069677231462000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/H2S-cccbdbexp_q0_s0_none | -197382071749828335227086286228589207263/6468262943871722144885791200000000000 Ha/e | -197382071749828335227086286228589207263/359347941326206785826988400000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/H3N-cccbdbexp_q0_s0_none | -14178616207487136323210916796342388466433/1096011221044930696772314620000000000000 Ha/e | -14178616207487136323210916796342388466433/109601122104493069677231462000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/H3N-g4865db_q0_s0_augccpcv5z | -14184031380620557054094416514798580261499/1096011221044930696772314620000000000000 Ha/e | -14184031380620557054094416514798580261499/109601122104493069677231462000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/H3N-g4865db_q0_s0_augccpcvqz | -14184031380620557054094416514798580261499/1096011221044930696772314620000000000000 Ha/e | -14184031380620557054094416514798580261499/109601122104493069677231462000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/H3N-g4865db_q0_s0_none | -14184031380620557054094416514798580261499/1096011221044930696772314620000000000000 Ha/e | -14184031380620557054094416514798580261499/109601122104493069677231462000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/H3N-gcfe3f5_q0_s0_none | -14178314478758879015283675507618857830513/1096011221044930696772314620000000000000 Ha/e | -14178314478758879015283675507618857830513/109601122104493069677231462000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/H3P-cccbdbexp_q0_s0_none | -978694956445376609374654883962574094829/32341314719358610724428956000000000000 Ha/e | -978694956445376609374654883962574094829/1796739706631033929134942000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/H4O2-s22n2_q0_s0_none | -350561479537309125490174257486820625146413511063152113171051874216877401227584354784650786985056885188064669/19182954998334281452606029461312948989568711033174408213632502770406331044441484028067434399970000000000000 Ha/e | -350561479537309125490174257486820625146413511063152113171051874216877401227584354784650786985056885188064669/959147749916714072630301473065647449478435551658720410681625138520316552222074201403371719998500000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/H4Si-cccbdbexp_q0_s0_none | -971845193292581424452020543001363148997/32341314719358610724428956000000000000 Ha/e | -971845193292581424452020543001363148997/1796739706631033929134942000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/HMg-R3.26866_q0_s1_none | -599626873970320853715537050527150037429/30223339731845058607963827400000000000 Ha/e | -599626873970320853715537050527150037429/2324872287065004508304909800000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/HN2O-bh76n2ohts_q0_s1_none | -12499881680746879484932818428197394483782231320191463736097861728367066221956593861/446998941219240397415672719185768917806847839205006388330099990796224000000000000 Ha/e | -12499881680746879484932818428197394483782231320191463736097861728367066221956593861/19434736574749582496333596486337779035080340835000277753482608295488000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/HN3-w411_q0_s0_none | -100590184044977455612388259578429387357387108289898252018058254893014537966433762445449950379898236922696446828535934636457892916142707923841099872163378689/3955328119765694874616512344143835310108156614712101675476250551830656028201349639511008749744829057905843415400983703248009155324600076897152000000000000 Ha/e | -100590184044977455612388259578429387357387108289898252018058254893014537966433762445449950379898236922696446828535934636457892916142707923841099872163378689/179787641807531585209841470188356150459461664305095530703465934174120728554606801795954943170219502632083791609135622874909507060209094404416000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/HNO-quest_q0_s0_none | -30010754813916043528854614080652106290980332787084744420134365830046245037921228731315779127/1409564750544814722560104541539903920174772191138351011846525551111714354094592000000000000 Ha/e | -30010754813916043528854614080652106290980332787084744420134365830046245037921228731315779127/88097796909050920160006533846243995010923261946146938240407846944482147130912000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/HNa-R3.56667_q0_s0_none | -39522488292628517215669690036897713049/2218432351030703097081311520000000000 Ha/e | -39522488292628517215669690036897713049/184869362585891924756775960000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R1.6_q0_s0_none | -141813124041368529549666151120979123/7075698264980448503536682000000000 Ha/e | -141813124041368529549666151120979123/505407018927174893109763000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R1.7548_q0_s0_none | -8948677366306728744661668233188397493/442231141561278031471042625000000000 Ha/e | -8948677366306728744661668233188397493/31587938682948430819360187500000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R1.9097_q0_s0_none | -4510096392955319542737183192905848507/221115570780639015735521312500000000 Ha/e | -4510096392955319542737183192905848507/15793969341474215409680093750000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R2.0645_q0_s0_none | -3311967500669431679555914223055051367828547485126024294238300244407/167942936401469919265239277472125391571318362338834162176000000000 Ha/e | -3311967500669431679555914223055051367828547485126024294238300244407/11995924028676422804659948390866099397951311595631011584000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R2.068_q0_s0_augccpcv5z | -9429926052080386145875937107150916319783209/478722221748799368673219094208000000000000 Ha/e | -9429926052080386145875937107150916319783209/34194444410628526333801363872000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R2.068_q0_s0_augccpcvqz | -9429926052080386145875937107150916319783209/478722221748799368673219094208000000000000 Ha/e | -9429926052080386145875937107150916319783209/34194444410628526333801363872000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R2.068_q0_s0_none | -9429926052080386145875937107150916319783209/478722221748799368673219094208000000000000 Ha/e | -9429926052080386145875937107150916319783209/34194444410628526333801363872000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R2.07927_q0_s0_none | -238800768463341429098211416855365897792414267268314014612614405033341/12167939591411474990300883145233582324249634484139988416000000000000 Ha/e | -238800768463341429098211416855365897792414267268314014612614405033341/869138542243676785021491653230970166017831034581427744000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R2.2194_q0_s0_none | -501507392465420325402184798747177523401452678197661603399804290642999489/26685870183355453696238630236754252240909918539537362985152000000000000 Ha/e | -501507392465420325402184798747177523401452678197661603399804290642999489/1906133584525389549731330731196732302922137038538383070368000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R2.3742_q0_s0_none | -183257890253114181302815885060918567424457247363002094898985092114059467/10179791113751597686259366857445424633639323816462964437056000000000000 Ha/e | -183257890253114181302815885060918567424457247363002094898985092114059467/727127936696542691875669061246101759545665986890211745504000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R2.48_q0_s0_none | -1215041359866960382819975207298978225816771/69420862396347697796131514944000000000000 Ha/e | -1215041359866960382819975207298978225816771/4958633028310549842580822496000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R2.529_q0_s0_none | -203766628391360139678290488736817014253288649566870773654893635404127/11786620145884415564967551426011937906740848929538183795200000000000 Ha/e | -203766628391360139678290488736817014253288649566870773654893635404127/841901438991743968926253673286566993338632066395584556800000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R2.6839_q0_s0_none | -867484780735198980850575612392831087269889634779736892833186327038817019/52034319795055441618352423653179407425885968247053837253696000000000000 Ha/e | -867484780735198980850575612392831087269889634779736892833186327038817019/3716737128218245829882315975227100530420426303360988375264000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R2.8387_q0_s0_none | -1127028424003062636422061342751525454266698225409213372507348755627241/69853765109486406848173634667189393131369148215896972992000000000000 Ha/e | -1127028424003062636422061342751525454266698225409213372507348755627241/4989554650677600489155259619084956652240653443992640928000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R2.9935_q0_s0_none | -194977288672250638704130945592795476900630486827721731410780831641991/12449039300080113135604947325810324611730357280591609152000000000000 Ha/e | -194977288672250638704130945592795476900630486827721731410780831641991/889217092862865223971781951843594615123596948613686368000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R3.1484_q0_s0_none | -4263904000058178550257673459825131509315721436836548402913343793526019/279706719150739173195574956564109750129024916071965657664000000000000 Ha/e | -4263904000058178550257673459825131509315721436836548402913343793526019/19979051367909940942541068326007839294930351147997546976000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R3.3032_q0_s0_none | -239229167774167894647517929981386058364791672020827955180468222987659/16085962887977528908825004022542554267651302951993692224000000000000 Ha/e | -239229167774167894647517929981386058364791672020827955180468222987659/1148997349141252064916071715895896733403664496570978016000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R3.36_q0_s0_none | -28759909695159777870351083963255979614593/1950430056921319292919407808000000000000 Ha/e | -28759909695159777870351083963255979614593/139316432637237092351386272000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R3.4581_q0_s0_none | -678996753531158575126274863855933190405545572443392651021034812643/46704097375604761524801533884433426535023239003341376000000000000 Ha/e | -678996753531158575126274863855933190405545572443392651021034812643/3336006955400340108914395277459530466787374214524384000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R3.6129_q0_s0_none | -19925904916191014496497668933519228519631364968681348217501227748437/1399524470012249327210327312267711596427653019490284684800000000000 Ha/e | -19925904916191014496497668933519228519631364968681348217501227748437/99966033572303523372166236590550828316260929963591763200000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R3.7677_q0_s0_none | -1432129267284594519650031466528110121417000103765750497332358580611188211/102548406134560078635401446532770845294845174607483662157376000000000000 Ha/e | -1432129267284594519650031466528110121417000103765750497332358580611188211/7324886152468577045385817609483631806774655329105975868384000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R3.9226_q0_s0_none | -1143552499500432620984067359044650532443592761172764662593562824061841697/83362675056279648176881348622783997515917529451193503062208000000000000 Ha/e | -1143552499500432620984067359044650532443592761172764662593562824061841697/5954476789734260584062953473055999822565537817942393075872000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R4.0774_q0_s0_none | -162033003987594591934191940348579258911762902385237859193313471069731/12009844298851368721196610656029231719762836071965657664000000000000 Ha/e | -162033003987594591934191940348579258911762902385237859193313471069731/857846021346526337228329332573516551411631147997546976000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R4.2323_q0_s0_none | -51567281667315126947528512879163057504071441316739422274602314129196137/3881791046249475529855220742558138453968949948215896972992000000000000 Ha/e | -51567281667315126947528512879163057504071441316739422274602314129196137/277270789017819680703944338754152746712067853443992640928000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R4.24_q0_s0_none | -2693619903453333477140287693183496910122347/202916964070073551622615427136000000000000 Ha/e | -2693619903453333477140287693183496910122347/14494068862148110830186816224000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R4.3871_q0_s0_none | -227559339138018323644930356359119265732375465228654518843670280249471/17379251133472422281782894470257692976539248929538183795200000000000 Ha/e | -227559339138018323644930356359119265732375465228654518843670280249471/1241375080962315877270206747875549498324232066395584556800000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R4.5419_q0_s0_none | -180454767596406612196715175069798203437140868511413749683655807157877/13970753021897281369634726933437878626273829643179394598400000000000 Ha/e | -180454767596406612196715175069798203437140868511413749683655807157877/997910930135520097831051923816991330448130688798528185600000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R4.6968_q0_s0_none | -35448379821568319676660561444498120173001075531377286828685178018651/2781470912681145454300550347745032324079307292354270272000000000000 Ha/e | -35448379821568319676660561444498120173001075531377286828685178018651/198676493762938961021467881981788023148521949453876448000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R4.8516_q0_s0_none | -16049464815145430977731925779124008535217999605819854545004824440630297/1275264191131036582358446526047804831254509062578951676608000000000000 Ha/e | -16049464815145430977731925779124008535217999605819854545004824440630297/91090299366502613025603323289128916518179218755639405472000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R5.0065_q0_s0_none | -108093431932178645903595524784683613386067585452471193027032729939273/8690962987307865330278043878029242865382076215896972992000000000000 Ha/e | -108093431932178645903595524784683613386067585452471193027032729939273/620783070521990380734145991287803061813005443992640928000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R5.12_q0_s0_none | -684372269483763843780877005579602537339/55478899396873082109707599872000000000 Ha/e | -684372269483763843780877005579602537339/3962778528348077293550542848000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R5.1613_q0_s0_none | -2065702106455830458067489561522457659752777881817557168576700244407/167942936401469919265239277472125391571318362338834162176000000000 Ha/e | -2065702106455830458067489561522457659752777881817557168576700244407/11995924028676422804659948390866099397951311595631011584000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R5.3161_q0_s0_none | -60855676829409030543184353459932933466113079429053979295416997873793/4999686922223250740049798358454778826884788855981076672000000000000 Ha/e | -60855676829409030543184353459932933466113079429053979295416997873793/357120494444517910003557025603912773348913489712934048000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R5.471_q0_s0_none | -1628697449529338139019640302767637397424124929594905091963375199006467/135137208121589052200071815926232627663924116071965657664000000000000 Ha/e | -1628697449529338139019640302767637397424124929594905091963375199006467/9652657722970646585719415423302330547423151147997546976000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R5.6258_q0_s0_none | -108292668156777247638592682977306296438435830010661476732939556167841/9069681942663016912038046188666428786772859880063262912000000000000 Ha/e | -108292668156777247638592682977306296438435830010661476732939556167841/647834424475929779431289013476173484769489991433090208000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R5.7806_q0_s0_none | -85704762264489778254894289468338742990092848126435771344735242470947921/7241699417631384422016327108255786702830902848486588435648000000000000 Ha/e | -85704762264489778254894289468338742990092848126435771344735242470947921/517264244116527458715451936303984764487921632034756316832000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R5.9355_q0_s0_none | -689527914936762295244782300033435508170115940619083063584915663311/58753065343935262959027089976966628581050227728503616000000000000 Ha/e | -689527914936762295244782300033435508170115940619083063584915663311/4196647524566804497073363569783330612932159123464544000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R6.0903_q0_s0_none | -93590363970689988087918960630861066138352524958923192966655493027368697/8038378722185855584259413852952271121230097805487654812352000000000000 Ha/e | -93590363970689988087918960630861066138352524958923192966655493027368697/574169908727561113161386703782305080087864128963403915168000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R6.2452_q0_s0_none | -130223378274612966724003561596420885342571002700883300470134864531926603/11269740770997142109394278388038702042928602046151532378176000000000000 Ha/e | -130223378274612966724003561596420885342571002700883300470134864531926603/804981483642653007813877027717050145923471574725109455584000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R6.4_q0_s0_none | -66298361130215712402724757204367187499/5779052020507612719761208320000000000 Ha/e | -66298361130215712402724757204367187499/412789430036258051411514880000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/N2-R6_q0_s0_none | -22813345788994780335594453795331849859633/1950430056921319292919407808000000000000 Ha/e | -22813345788994780335594453795331849859633/139316432637237092351386272000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/O2-R2.28241_q0_s2_none | -76001027580039681256251888571049915125789800252006769513317642181583/3579411659655432740197865735887949657274143689393304064000000000000 Ha/e | -76001027580039681256251888571049915125789800252006769513317642181583/223713228728464546262366608492996853579633980587081504000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/O3-ga30829_q0_s0_augccpcv5z | -2084205716792861107313763221076239043344946517/70343174468125233089527058698752000000000000 Ha/e | -2084205716792861107313763221076239043344946517/2930965602838551378730294112448000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/O3-ga30829_q0_s0_augccpcvqz | -2084205716792861107313763221076239043344946517/70343174468125233089527058698752000000000000 Ha/e | -2084205716792861107313763221076239043344946517/2930965602838551378730294112448000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/O3-ga30829_q0_s0_none | -2084205716792861107313763221076239043344946517/70343174468125233089527058698752000000000000 Ha/e | -2084205716792861107313763221076239043344946517/2930965602838551378730294112448000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |
| Molecule/O3-w411_q0_s0_none | -103935629278621205946083623156932001511737116301971289756727449742635151/3450473635290288441054842433914816642209729273977257154048000000000000 Ha/e | -103935629278621205946083623156932001511737116301971289756727449742635151/143769734803762018377285101413117360092072053082385714752000000000000 | MOLECULE-SHELL-IMS-SYNERGY | ready, original rigorous continuum floor |

### Complete all-electron molecule lower-bound coverage (2026-12-25 UTC)

19 previously uncovered official geometries, up to 116 electrons. Exact multisite IMS with rigorous spin-occupation min-plus; independent full two-dimensional spin replay verified 83 groups and all 19 totals. The [proof archive and coverage audit](https://github.com/jjoshua2/open-problems/tree/1332cb804d2012c0958562f163fe2b5544308b6b/research/certified-molecule-ims-large) checks 348 official source blobs at pinned source commit, of which 273 are all-electron now covered and 75 explicit ECP systems deliberately excluded. All new floors materially improve the elementary bare united-atom baseline (61.6–87.5% of gap to listed numerical energy), not a claim of chemical accuracy.

| QMBL instance | Certified physical lower E/electron | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Molecule/C10H8-g5c0a57_q0_s0_none | -340295996789940505960711/6136288526200000000000 Ha/e | -340295996789940505960711/90239537150000000000 | MOLECULE-IMS-LARGE | ready, original exact continuum lower certificate |
| Molecule/C12H12O2-s22n22_q0_s0_none | -19407994228713135209162785646383843829925313/192872172519716724831157722900000000000000 Ha/e | -19407994228713135209162785646383843829925313/1928721725197167248311577229000000000000 | MOLECULE-IMS-LARGE | ready, original exact continuum lower certificate |
| Molecule/C2H2N4-quest_q0_s0_none | -1072367339020612372779677404633686407018789287/20888606974365279670104409113550500000000000 Ha/e | -1072367339020612372779677404633686407018789287/497347785103935230240581169370250000000000 | MOLECULE-IMS-LARGE | ready, original exact continuum lower certificate |
| Molecule/C2H4O4-s22n3_q0_s0_none | -16800580757825364291272443146662108547263021/314293498374557216380958132712000000000000 Ha/e | -16800580757825364291272443146662108547263021/6547781216136608674603294431500000000000 | MOLECULE-IMS-LARGE | ready, original exact continuum lower certificate |
| Molecule/C2H6N2O2-s22n4_q0_s0_none | -11603108453066228146046709034371533917135723/220641592601929168721193472545600000000000 Ha/e | -11603108453066228146046709034371533917135723/4596699845873524348358197344700000000000 | MOLECULE-IMS-LARGE | ready, original exact continuum lower certificate |
| Molecule/C4H8-s22n9_q0_s0_none | -2529041547917051110213496724161726368490243/74573719907650350288227802896000000000000 Ha/e | -2529041547917051110213496724161726368490243/2330428747114073446507118840500000000000 | MOLECULE-IMS-LARGE | ready, original exact continuum lower certificate |
| Molecule/C5H4O-quest_q0_s0_none | -6306525644856314680878097998118687806716204785663/111571256494117495019409739046425338000000000000 Ha/e | -6306525644856314680878097998118687806716204785663/2656458487955178452843089024914889000000000000 | MOLECULE-IMS-LARGE | ready, original exact continuum lower certificate |
| Molecule/C5H8-bh76c5h8_q0_s0_none | -22974703122067080048045281/596522478945500000000000 Ha/e | -22974703122067080048045281/15697959972250000000000 | MOLECULE-IMS-LARGE | ready, original exact continuum lower certificate |
| Molecule/C5H8-bh76rkt22_q0_s0_none | -573457831304604101422183/13454778351000000000000 Ha/e | -573457831304604101422183/354073114500000000000 | MOLECULE-IMS-LARGE | ready, original exact continuum lower certificate |
| Molecule/C6H6-gc44c45_q0_s0_none | -2307083625561869879666671483016766214874411/47505574156771849674350593513500000000000 Ha/e | -16149585378933089157666700381117363504120877/7917595692795308279058432252250000000000 | MOLECULE-IMS-LARGE | ready, original exact continuum lower certificate |
| Molecule/C6H6-ge81a97_q0_s0_none | -64598042846113571567037931/1329397604682000000000000 Ha/e | -64598042846113571567037931/31652323921000000000000 | MOLECULE-IMS-LARGE | ready, original exact continuum lower certificate |
| Molecule/C6H6-quest_q0_s0_none | -31241867417487640463002898599066237455359/641296216163396917578194087250000000000 Ha/e | -31241867417487640463002898599066237455359/15268957527699926609004621125000000000 | MOLECULE-IMS-LARGE | ready, original exact continuum lower certificate |
| Molecule/C6H8O-s22n17_q0_s0_none | -51767966382909459774676498452356019678410549/676933882685357313375652860853000000000000 Ha/e | -51767966382909459774676498452356019678410549/13017959282410717564916401170250000000000 | MOLECULE-IMS-LARGE | ready, original exact continuum lower certificate |
| Molecule/C7H8-gd2029b_q0_s0_none | -918552746719935477953263/14490014315000000000000 Ha/e | -918552746719935477953263/289800286300000000000 | MOLECULE-IMS-LARGE | ready, original exact continuum lower certificate |
| Molecule/C8H8N4O4-s22n13_q0_s0_none | -686478176826949232418269827352531895196770133/4234912768400561014032605197284000000000000 Ha/e | -686478176826949232418269827352531895196770133/36507868693108284603729355149000000000000 | MOLECULE-IMS-LARGE | ready, original exact continuum lower certificate |
| Molecule/C8H8N4O4-s22n5_q0_s0_none | -370551804145477915744099298527877403644199903/4683648136110472494474788048588000000000000 Ha/e | -370551804145477915744099298527877403644199903/40376277035435107710989552143000000000000 | MOLECULE-IMS-LARGE | ready, original exact continuum lower certificate |
| Molecule/CCl4-g7491a7_q0_s0_none | -477616828437893109583039/3675425095800000000000 Ha/e | -477616828437893109583039/49667906700000000000 | MOLECULE-IMS-LARGE | ready, original exact continuum lower certificate |
| Molecule/CH3Cl2-bh76clch3clcomp_q-1_s0_none | -793376641928563602022409/19680148273500000000000 Ha/e | -793376641928563602022409/447276097125000000000 | MOLECULE-IMS-LARGE | ready, original exact continuum lower certificate |
| Molecule/CH3Cl2-bh76clch3clts_q-1_s0_none | -30336850067337973529191/769076277200000000000 Ha/e | -30336850067337973529191/17479006300000000000 | MOLECULE-IMS-LARGE | ready, original exact continuum lower certificate |

### Water finite-basis multiple density fluctuations (2026-12-25 UTC)

Four Coulomb-metric jointly bounded factors with allocated Pauli excitation gap, exact rational PSD and two independent directed integral checks. [Proof](https://github.com/jjoshua2/open-problems/tree/12e3b22d49a048dca2c0172d976d0e73974caea6/research/certified-water-multivariance). Restricted to the named finite 6-311G space.

| QMBL instance | Certified physical lower energy | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Molecule/H2O-ge8915f_q0_s0_6311g | -7984789/1000000 Ha/e | -7984789/100000 | MOLECULE-PG-MULTIVARIANCE | ready, finite named Gaussian basis only; independent exact PSD/spectral checks |

### Axial finite-basis diatomic screened-density lower bounds (2026-12-25 UTC)

Five independently audited Li2/N2/CO QZ and 5Z finite basis certificates, with signed multiscale G screening and retained variance where helpful. Exact BSE/source hashes, spherical angular harmonics and independent directed integral/spectral checks. Skeptical strict directed constants replay passed all five; HLi remains conditional and is NOT registered. [Proof](https://github.com/jjoshua2/open-problems/tree/12e3b22d49a048dca2c0172d976d0e73974caea6/research/certified-diatom-axial-g). No continuum claim.

| QMBL instance | Certified physical lower energy | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Molecule/CO-R2.173_q0_s0_augccpcv5z | -25532751/2800000 Ha/e | -25532751/200000 | MOLECULE-AXIAL-MULTISMEAR-G | ready, finite named Gaussian basis only; independent exact PSD/spectral checks |
| Molecule/CO-R2.173_q0_s0_augccpcvqz | -3647437/400000 Ha/e | -25532059/200000 | MOLECULE-AXIAL-MULTISMEAR-G-VARIANCE | ready, finite named Gaussian basis only; independent exact PSD/spectral checks |
| Molecule/Li2-R5.051_q0_s0_augccpcvqz | -8895947/3000000 Ha/e | -8895947/500000 | MOLECULE-AXIAL-MULTISMEAR-G | ready, finite named Gaussian basis only; independent exact PSD/spectral checks |
| Molecule/N2-R2.068_q0_s0_augccpcv5z | -123291201/14000000 Ha/e | -123291201/1000000 | MOLECULE-AXIAL-MULTISMEAR-G | ready, finite named Gaussian basis only; independent exact PSD/spectral checks |
| Molecule/N2-R2.068_q0_s0_augccpcvqz | -123286423/14000000 Ha/e | -123286423/1000000 | MOLECULE-AXIAL-MULTISMEAR-G-VARIANCE | ready, finite named Gaussian basis only; independent exact PSD/spectral checks |

### Adaptive nonorthogonal molecular tree IMS and halfspace dual bounds (2026-12-25 UTC)

All nineteen large molecular floors improve again. Binary adaptive tree mixing rational projection directions retains complete squared partition; gradients cross-cancel, same-direction disjoint strips use maximum, different directions sum. Exact nonnegative dual combinations of support halfspaces tighten 626 external nuclear distances. [Proof, source hashes, independent full-spin replay and ablation](https://github.com/jjoshua2/open-problems/tree/90a21a1837be9c55fde4fbe8fcfe36fbe1c4286f/research/certified-molecule-adaptive-tree-ims). 66 exponential tables (659 exact determinant checks) and 57 screened/capped spectra (798 radial checks) independently verified; 38 comparison and 19 main exact occupation minima. No new distinct coverage.

| QMBL instance | Certified physical lower E/electron | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Molecule/C10H8-g5c0a57_q0_s0_none | -3902180429763188919308531261240630343621111133/89146210781688358718198346997548600000000000 Ha/e | -3902180429763188919308531261240630343621111133/1310973687966005275267622749963950000000000 | MOLECULE-IMS-ADAPTIVE-TREE | ready, original exact continuum lower certificate |
| Molecule/C12H12O2-s22n22_q0_s0_none | -175370543782381782379750558881079708781603214891607138555285654317097041129596590842549185628793311631533610655820442020377727176275613/2816197848579955332094776847832373177770901312143121427347421295724881073244264426399762614201521646400893730299958812900000000000000 Ha/e | -175370543782381782379750558881079708781603214891607138555285654317097041129596590842549185628793311631533610655820442020377727176275613/28161978485799553320947768478323731777709013121431214273474212957248810732442644263997626142015216464008937302999588129000000000000 | MOLECULE-IMS-ADAPTIVE-TREE | ready, original exact continuum lower certificate |
| Molecule/C2H2N4-quest_q0_s0_none | -156442049329994552836761236614067229793806978515914211817183035092314622547/4161286566295033735294788693120593639119469505141031158920290500000000000 Ha/e | -156442049329994552836761236614067229793806978515914211817183035092314622547/99078251578453184173685445074299848550463559646215027593340250000000000 | MOLECULE-IMS-ADAPTIVE-TREE | ready, original exact continuum lower certificate |
| Molecule/C2H4O4-s22n3_q0_s0_none | -116993078629061241830308518546329056726260179293875225532891444854380775667004679810790203064694828903/3281104942611882652253514027964221365320044987636646627960281955407731746744347705278616000000000000 Ha/e | -116993078629061241830308518546329056726260179293875225532891444854380775667004679810790203064694828903/68356352971080888588614875582587945110834270575763471415839207404327744723840577193304500000000000 | MOLECULE-IMS-ADAPTIVE-TREE | ready, original exact continuum lower certificate |
| Molecule/C2H6N2O2-s22n4_q0_s0_none | -168972845088815592533713069170973575086478826235086629472878863334309514331908730327129346704855571192001/4815257630968486158312794687790966325949533413003958622523441963956001373224596133590011627200000000000 Ha/e | -168972845088815592533713069170973575086478826235086629472878863334309514331908730327129346704855571192001/100317867311843461631516555995645131790615279437582471302571707582416695275512419449791908900000000000 | MOLECULE-IMS-ADAPTIVE-TREE | ready, original exact continuum lower certificate |
| Molecule/C4H8-s22n9_q0_s0_none | -42126783323992057090255888844974904553339984516446784554705341245961/1737605106914958781692155872761196425310440853555282992000000000000 Ha/e | -42126783323992057090255888844974904553339984516446784554705341245961/54300159591092461927879871023787388290951276673602593500000000000 | MOLECULE-IMS-ADAPTIVE-TREE | ready, original exact continuum lower certificate |
| Molecule/C5H4O-quest_q0_s0_none | -35790176792265105204594665210025683050888014098527554957088210412794247362035761/1011416492984896752643629203002197649201423357223662027848735492486000000000000 Ha/e | -250531237545855736432162656470179781356216098689692884699617472889559731534250327/168569415497482792107271533833699608200237226203943671308122582081000000000000 | MOLECULE-IMS-ADAPTIVE-TREE | ready, original exact continuum lower certificate |
| Molecule/C5H8-bh76c5h8_q0_s0_none | -6425090055821694404948567348414578292329/229793415862122612657704409500000000000 Ha/e | -6425090055821694404948567348414578292329/6047195154266384543623800250000000000 | MOLECULE-IMS-ADAPTIVE-TREE | ready, original exact continuum lower certificate |
| Molecule/C5H8-bh76rkt22_q0_s0_none | -9506836126860335725739130203901344172178805321/289309330729154719116153092006337000000000000 Ha/e | -9506836126860335725739130203901344172178805321/7613403440240913660951397158061500000000000 | MOLECULE-IMS-ADAPTIVE-TREE | ready, original exact continuum lower certificate |
| Molecule/C6H6-gc44c45_q0_s0_none | -463687480117864158039716516798093281377266238472259010834829804843560594449/13652579045432971414408240227878623465002616885460546563207621500000000000 Ha/e | -3245812360825049106278015617586652969640863669305813075843808633904924161143/2275429840905495235734706704646437244167102814243424427201270250000000000 | MOLECULE-IMS-ADAPTIVE-TREE | ready, original exact continuum lower certificate |
| Molecule/C6H6-ge81a97_q0_s0_none | -249993905294682858549004029047291/7341523080918040602000000000000 Ha/e | -249993905294682858549004029047291/174798168593286681000000000000 | MOLECULE-IMS-ADAPTIVE-TREE | ready, original exact continuum lower certificate |
| Molecule/C6H6-quest_q0_s0_none | -401934150827218670155490208106624512464511594954075003770744981186784638401/11799968700631181614654396971719019116434530864303054008117291812500000000 Ha/e | -401934150827218670155490208106624512464511594954075003770744981186784638401/280951635729313847967961832659976645629393592007215571621840281250000000 | MOLECULE-IMS-ADAPTIVE-TREE | ready, original exact continuum lower certificate |
| Molecule/C6H8O-s22n17_q0_s0_none | -18839809877562684363412205712159980390765138829420265535698253863315366939/452608731500769364818958497453702256615519729048458401521183000000000000 Ha/e | -18839809877562684363412205712159980390765138829420265535698253863315366939/8704014067322487784979971104878889550298456327854969260022750000000000 | MOLECULE-IMS-ADAPTIVE-TREE | ready, original exact continuum lower certificate |
| Molecule/C7H8-gd2029b_q0_s0_none | -31668970635850122302576358500133107/867876264213234629535000000000000 Ha/e | -31668970635850122302576358500133107/17357525284264692590700000000000 | MOLECULE-IMS-ADAPTIVE-TREE | ready, original exact continuum lower certificate |
| Molecule/C8H8N4O4-s22n13_q0_s0_none | -3838686222061523674315601529629301397899093285482163452906474272114749167143248321164559886582375892383747886049252568771315572845531/51178147936786476220817902570931144954801547695258908366315288632612292947846895245203621966425927436580311944282897788000000000000 Ha/e | -3838686222061523674315601529629301397899093285482163452906474272114749167143248321164559886582375892383747886049252568771315572845531/441190930489538588110499160094234008231047824959128520399269729591485284033162890044858810055395926177416482278300843000000000000 | MOLECULE-IMS-ADAPTIVE-TREE | ready, original exact continuum lower certificate |
| Molecule/C8H8N4O4-s22n5_q0_s0_none | -101159633566567579301484602178241915984185663877490183527865134146327599894074219163388129194812307269/1666658841359410204031516112593345931952503405582853531237534182217455229188945519463524000000000000 Ha/e | -101159633566567579301484602178241915984185663877490183527865134146327599894074219163388129194812307269/14367748632408708655444104418908154585797443151576323545151156743253924389559875167789000000000000 | MOLECULE-IMS-ADAPTIVE-TREE | ready, original exact continuum lower certificate |
| Molecule/CCl4-g7491a7_q0_s0_none | -136842531322813788236452273/1863440523570600000000000 Ha/e | -136842531322813788236452273/25181628696900000000000 | MOLECULE-IMS-ADAPTIVE-TREE | ready, original exact continuum lower certificate |
| Molecule/CH3Cl2-bh76clch3clcomp_q-1_s0_none | -323187347151322307752960662852150814896061/8477427572778527432218085106500000000000 Ha/e | -323187347151322307752960662852150814896061/192668808472239259823138297875000000000 | MOLECULE-IMS-ADAPTIVE-TREE | ready, original exact continuum lower certificate |
| Molecule/CH3Cl2-bh76clch3clts_q-1_s0_none | -2647018681257831546181/69916025200000000000 Ha/e | -29117205493836147007991/17479006300000000000 | MOLECULE-IMS-ADAPTIVE-TREE | ready, original exact continuum lower certificate |

### Adaptive continuum molecular localization transfer to smaller systems (2026-12-25 UTC)

74 strict improvements among 254 exact official all-electron inputs; 180 nonwins retained. Includes 18 unequal-spin winners, exact full-spin minimum comparisons and independent rational radial/LDL replay. Continuum floor also holds under named Gaussian restrictions by Rayleigh restriction. [Proof, split archive and reassembly instructions](https://github.com/jjoshua2/open-problems/tree/4ca80f0e0a8e5814744a75f4c93b86114db94134/research/certified-molecular-tree-small).

| QMBL instance | Certified physical lower energy | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Molecule/BeO-R3.215_q0_s0_none | -8683975388198456897/620173500000000000 Ha/e | -8683975388198456897/51681125000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/BeO-R3.315_q0_s0_none | -4546321685875418431/329676750000000000 Ha/e | -4546321685875418431/27473062500000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/BeO-R3.415_q0_s0_none | -37153181278793183/2733333984375000 Ha/e | -37153181278793183/227777832031250 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/BeO-R3.515_q0_s2_none | -621230530944253423/46332093750000000 Ha/e | -621230530944253423/3861007812500000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/BeO-R4.015_q0_s0_none | -2446120942963341947/193442700000000000 Ha/e | -2446120942963341947/16120225000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/BeO-R4.015_q0_s2_none | -2446120942963341947/193442700000000000 Ha/e | -2446120942963341947/16120225000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/BeO-R4.515_q0_s2_none | -234441225974738767/19414500000000000 Ha/e | -234441225974738767/1617875000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/BeO-R5.015_q0_s2_none | -17515866059894569199/1509013500000000000 Ha/e | -17515866059894569199/125751125000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/BeO-R5.515_q0_s2_none | -10254755592630084959/912456750000000000 Ha/e | -10254755592630084959/76038062500000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/BeO-R6.015_q0_s2_none | -109957095428221297/10050062500000000 Ha/e | -329871286284663891/2512515625000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/BeO-R6.515_q0_s2_none | -9079843447156762849/848904500000000000 Ha/e | -27239530341470288547/212226125000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/BeO-R7.015_q0_s2_none | -967997011642194139/92269171875000000 Ha/e | -967997011642194139/7689097656250000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/BeO-R7.515_q0_s2_none | -776885660117498227/75300300000000000 Ha/e | -776885660117498227/6275025000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/BeO-R8.015_q0_s2_none | -1119753752560134827/110126100000000000 Ha/e | -1119753752560134827/9177175000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/BeO-R8.515_q0_s2_none | -43670484276487493369/4350313500000000000 Ha/e | -43670484276487493369/362526125000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/BeO-R9.015_q0_s2_none | -5377462612728182459/541801500000000000 Ha/e | -5377462612728182459/45150125000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/C2-R3.05474_q0_s2_none | -71761885614054129791549133051393428206047373/5467646718407510158269919020481500000000000 Ha/e | -71761885614054129791549133051393428206047373/455637226533959179855826585040125000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/C2-R3.05607_q0_s2_none | -91911840244720182625912255825158611490887377/7004650369533495850922162128443000000000000 Ha/e | -91911840244720182625912255825158611490887377/583720864127791320910180177370250000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/C2H2O2-quest_q0_s0_none | -1971140909345165365491507932509669661875596316302520717529739871384961026294851/67661674042497883702417736383976939550919847561253314557772224517500000000000 Ha/e | -5913422728035496096474523797529008985626788948907562152589219614154883078884553/6766167404249788370241773638397693955091984756125331455777222451750000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/C2H5-bh76c2h5_q0_s1_none | -9283718656975258889925691/506124502069500000000000 Ha/e | -9283718656975258889925691/29772029533500000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/C2H5-bh76c2h5ts_q0_s1_none | -7578631598213731376263160795259780631/395312867182299904615978200000000000 Ha/e | -7578631598213731376263160795259780631/23253698069547053212704600000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/C2H6-bbmep05_q0_s0_none | -982896674507745906914788822473011709353162733774794035014099478112349089323016447/50591676772981565005618144058793411269195743900963378542426849936654000000000000 Ha/e | -982896674507745906914788822473011709353162733774794035014099478112349089323016447/2810648709610086944756563558821856181621985772275743252357047218703000000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/C2H6-bbmep06_q0_s0_none | -988487054367200499722097149160345739905660370863355342666416928056842392592260003/50881286150265237895091500370457189283330468713836540278384242995050500000000000 Ha/e | -988487054367200499722097149160345739905660370863355342666416928056842392592260003/2826738119459179883060638909469843849073914928546474459910235721947250000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/C2H6-bbmep07_q0_s0_none | -19559490921016917006715812999338214896946615554526174124598485869028140175212433/976201579559357145907236038078021234705526633185172174227990484726000000000000 Ha/e | -19559490921016917006715812999338214896946615554526174124598485869028140175212433/54233421086630952550402002115445624150307035176954009679332804707000000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/C2H6-bbmep08_q0_s0_none | -50384080087343046521271435301107653192194406460708302611703412184699660023765239/2460729466711092500474058349424901896641418985116491863435270614266800000000000 Ha/e | -50384080087343046521271435301107653192194406460708302611703412184699660023765239/136707192595060694470781019412494549813412165839805103524181700792600000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/C2H6-bbmep09_q0_s0_none | -728063996760233098148525305575125481711137920945267147634300031893470962595922497/36892607663012091480689173033075389725796078633359712110328125271498000000000000 Ha/e | -728063996760233098148525305575125481711137920945267147634300031893470962595922497/2049589314611782860038287390726410540322004368519984006129340292861000000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/C2H6-bbmep10_q0_s0_none | -1698883538852625157791280057968701240387583335482747042381241342239861330456657/86632919531558188974120460974322934779433389975378477546664699499450000000000 Ha/e | -1698883538852625157791280057968701240387583335482747042381241342239861330456657/4812939973975454943006692276351274154412966109743248752592483305525000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/C2H6-bbmep11_q0_s0_none | -14249399834945894655298956672642022155347237377881731977380074377584336246617197/727255527982328446138696273981648371188510511110483349953318759814000000000000 Ha/e | -14249399834945894655298956672642022155347237377881731977380074377584336246617197/40403084887907135896594237443424909510472806172804630552962153323000000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/C2H6-bbmep12_q0_s0_none | -3215542922548795282862063127963021166200158201167232578205824456071932281888460533/165937656951117513433412413339844091970197389129566382138278612957338000000000000 Ha/e | -3215542922548795282862063127963021166200158201167232578205824456071932281888460533/9218758719506528524078467407769116220566521618309243452126589608741000000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/C2H6-bbmep13_q0_s0_none | -26529307434104674242503358921847793715889616491872185575992706351496167854735929/1379177312145442096848869492742397219216883549924033837571846306381000000000000 Ha/e | -26529307434104674242503358921847793715889616491872185575992706351496167854735929/76620961785857894269381638485688734400937974995779657642880350354500000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/C2H6-bbmep14_q0_s0_none | -779046553404623188114490544181462915477597992378760885934536419004416254577591079/40820385796432184880532473305999514073184113895475773837800594819961097600000000 Ha/e | -779046553404623188114490544181462915477597992378760885934536419004416254577591079/2267799210912899160029581850333306337399117438637542990988921934442283200000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/C2H6-bbmep15_q0_s0_none | -18464950567477038794135773434523985090599599808488652831810838273336707147039591/972546990740563197127881901426467762290148116043795697936848984774000000000000 Ha/e | -18464950567477038794135773434523985090599599808488652831810838273336707147039591/54030388374475733173771216745914875682786006446877538774269388043000000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/C2H6-bbmep16_q0_s0_none | -2917710830168060590208636876181082253296655441278574621339486077185063876023187058243/154522478345450006894284494747978175169896322134919228413059510179413734000000000000 Ha/e | -2917710830168060590208636876181082253296655441278574621339486077185063876023187058243/8584582130302778160793583041554343064994240118606623800725528343300763000000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/C2H6-bbmep17_q0_s0_none | -13803607352307524001876756022877815084148319547067004739335005721879020901312493787/734324595582579908568303249645871116426343313688193456541914446522726000000000000 Ha/e | -13803607352307524001876756022877815084148319547067004739335005721879020901312493787/40795810865698883809350180535881728690352406316010747585661913695707000000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/C2H6-bbmep18_q0_s0_none | -748275168222945088303778516593086331165378099118906434462693593791016718518524552117/39884706632197497565340805714782494778144538818734073921412586800000538800000000000 Ha/e | -748275168222945088303778516593086331165378099118906434462693593791016718518524552117/2215817035122083198074489206376805265452474378818559662300699266666696600000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/C2H6-bbmep19_q0_s0_none | -2555032323281077142290259838852245187402491684489600753773345146203554595060466810731/136588095711047380574068479781434803995990838874715707079061295372135723000000000000 Ha/e | -2555032323281077142290259838852245187402491684489600753773345146203554595060466810731/7588227539502632254114915543413044666443935493039761504392294187340873500000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/C2H7N-bh76rkt19_q0_s2_none | -1325135485038482695663357868975106763/55786280656229162131512250000000000 Ha/e | -17226761305500275043623652296676387919/27893140328114581065756125000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/C4H6-g7e886a_q0_s0_augccpcvqz | -61417287615070911102491131023190909/1860104483017554589335000000000000 Ha/e | -61417287615070911102491131023190909/62003482767251819644500000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/C4H6-g7e886a_q0_s0_none | -61417287615070911102491131023190909/1860104483017554589335000000000000 Ha/e | -61417287615070911102491131023190909/62003482767251819644500000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/C4H6-quest_q0_s0_none | -119850507819057002014355810655285202203697313/4562882056963401628614373810545000000000000 Ha/e | -119850507819057002014355810655285202203697313/152096068565446720953812460351500000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/C4H6-s22n16_q0_s0_none | -112297657528587479751864359001346115621603333002087207592957633932860859/5165133365973997042533108387377406659889414145777990315230000000000000 Ha/e | -112297657528587479751864359001346115621603333002087207592957633932860859/172171112199133234751103612912580221996313804859266343841000000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/CH3F2-bh76fch3fcomp_q-1_s0_none | -27682168752676038829454189/1219540839085800000000000 Ha/e | -27682168752676038829454189/43555029967350000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/CH3F2-bh76fch3fts_q-1_s0_none | -616855306118535095880566602472797/27699836674338813684000000000000 Ha/e | -616855306118535095880566602472797/989279881226386203000000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/CH3NO-bbmep00_q0_s0_none | -126588527127281739518443418872523809843876824811/4615505634487298853165040621192332000000000000 Ha/e | -126588527127281739518443418872523809843876824811/192312734770304118881876692549680500000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/CH3NO-bbmep01_q0_s0_none | -440460228472001941879655140778130258555473092003033026006962641027864903800788344626401/15832953885432924214806237351225687992065366238618637714907113563512695384000000000000 Ha/e | -440460228472001941879655140778130258555473092003033026006962641027864903800788344626401/659706411893038508950259889634403666336056926609109904787796398479695641000000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/CH3NO-bbmep02_q0_s0_none | -972936067437152375726264811730435682495133192645469697630048299708200400419629450530033/35776172659906721583919127372121192052464909507172806059599789573479260172000000000000 Ha/e | -972936067437152375726264811730435682495133192645469697630048299708200400419629450530033/1490673860829446732663296973838383002186037896132200252483324565561635840500000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/CH3NO-bbmep03_q0_s0_none | -4312825324396728661813594877991042010964574182125251471263014866025335245164833721/159072629841291040766110873856894544279790495095107522070903671556732000000000000 Ha/e | -4312825324396728661813594877991042010964574182125251471263014866025335245164833721/6628026243387126698587953077370606011657937295629480086287652981530500000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/CH3NO-bbmep04_q0_s0_none | -2706755343516562446274961619600471909166643757230988869787759042287091188932693/98804727496043339740670166990011645539280549806216996547999838952560000000000 Ha/e | -2706755343516562446274961619600471909166643757230988869787759042287091188932693/4116863645668472489194590291250485230803356241925708189499993289690000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/CH3NO-bbmep05_q0_s0_none | -36893178726749023510063723052600675706103022410952081503702315775002240165840700587319/1369787692961852693879979902870209956099724957404541757222888849390160964000000000000 Ha/e | -110679536180247070530191169157802027118309067232856244511106947325006720497522101761957/171223461620231586734997487858776244512465619675567719652861106173770120500000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/CH3NO-bbmep06_q0_s0_none | -123643169633604999684754260628267764526368041152961061209806452243794746643115169729/4467494068481402894281363881342202914715235423590934988694616273687256000000000000 Ha/e | -123643169633604999684754260628267764526368041152961061209806452243794746643115169729/186145586186725120595056828389258454779801475982955624528942344736969000000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/CH3NO-bbmep07_q0_s0_none | -6574237685283577606017615926480268020601680308665279113643530869125078985302025037/239526279242535172521358378525642563948845379776537766195237065772340500000000000 Ha/e | -6574237685283577606017615926480268020601680308665279113643530869125078985302025037/9980261635105632188389932438568440164535224157355740258134877740514187500000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/CH3NO-bbmep08_q0_s0_none | -1276211815111790906278645006657030837491336068213612743851090975798777432607322481571/49161376154939448180646991854797597550382923917498709239218693015250456000000000000 Ha/e | -1276211815111790906278645006657030837491336068213612743851090975798777432607322481571/2048390673122477007526957993949899897932621829895779551634112208968769000000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/CH3NO-bbmep09_q0_s0_none | -105622870232318885372011608618146226415108095792813937164356539487473917918111448107/4132570440791962057186530166016492544548450454929541018617704843880392000000000000 Ha/e | -316868610696956656116034825854438679245324287378441811493069618462421753754334344321/516571305098995257148316270752061568068556306866192627327213105485049000000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/CH3NO-bbmep10_q0_s0_none | -422784000693016343159678524492599091064845468102902144409368887362747394397043758025339367/16378896268995108053379871255464094983129535667178429425880667001660598157209000000000000 Ha/e | -422784000693016343159678524492599091064845468102902144409368887362747394397043758025339367/682454011208129502224161302311003957630397319465767892745027791735858256550375000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/CH3NO-bbmep11_q0_s0_none | -24562986627247678164175877973932849125023505089484427418088421899768827786767787121163/920067392742067489122975693565536111430513437215464262892446687558082324000000000000 Ha/e | -24562986627247678164175877973932849125023505089484427418088421899768827786767787121163/38336141364252812046790653898564004642938059883977677620518611981586763500000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/CH3NO-bbmep12_q0_s0_none | -130963166495919743575846247931615385244522288654262260156467350879934612179637496896031/4546906613324273993359595155347212325669346424618232022101228097660775544000000000000 Ha/e | -130963166495919743575846247931615385244522288654262260156467350879934612179637496896031/189454442221844749723316464806133846902889434359093000920884504069198981000000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/CH3NO-bbmep13_q0_s0_none | -351168136393615878751900788234024922834576465470935246743062433616645026921379006989994631587420641243587197069790975129953/12420124301586134954960915362412863960631393189480633033468784132472259387998929817169547529408615665045141729600000000000 Ha/e | -351168136393615878751900788234024922834576465470935246743062433616645026921379006989994631587420641243587197069790975129953/517505179232755623123371473433869331692974716228359709727866005519677474499955409048731147058692319376880905400000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/CH3NO-bbmep14_q0_s0_none | -292678818998774288882481489094428470552096061324448202032198944778361065784713964269584295781402441446094960556517391717/10436407145649277653723630905048818654940843743627219559929446247157274052403625126841883685835585364003052000000000000 Ha/e | -292678818998774288882481489094428470552096061324448202032198944778361065784713964269584295781402441446094960556517391717/434850297735386568905151287710367443955868489317800814997060260298219752183484380285078486909816056833460500000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/CH3NO-bbmep15_q0_s0_none | -4584688155744955381584921337068010711569409728681572999628766076519150190780556467002964653963483367998844855353223486915391/165172681535921329233378822290072310320794393971834114002448061852881520699922691714772147142793183752351451528000000000000 Ha/e | -4584688155744955381584921337068010711569409728681572999628766076519150190780556467002964653963483367998844855353223486915391/6882195063996722051390784262086346263366433082159754750102002577203396695830112154782172797616382656347977147000000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/CH3NO-bbmep16_q0_s0_none | -136186805800818149746294579197915307544222975394893124918513035106537555409507794442169/4896685488246606665054028033371306121582233480405992291220864107400806152000000000000 Ha/e | -136186805800818149746294579197915307544222975394893124918513035106537555409507794442169/204028562010275277710584501390471088399259728350249678800869337808366923000000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/CH3NO-bbmep17_q0_s0_none | -6836773739309349888369372599490875432236806441902859093322108571048926578994398020161/250832977371650613365109702685449036649378561158383038472883517498898088000000000000 Ha/e | -6836773739309349888369372599490875432236806441902859093322108571048926578994398020161/10451374057152108890212904278560376527057440048265959936370146562454087000000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/CH3NO-bbmep18_q0_s0_none | -215058210460249020692907558865173750741492763269296319170989869229393460671439977/7966335672690511463576989431068159705702777371317088722823437509844000000000000 Ha/e | -215058210460249020692907558865173750741492763269296319170989869229393460671439977/331930653028771310982374559627839987737615723804878696784309896243500000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/CH3NO-bbmep19_q0_s0_none | -113833245477320459042683564043466293272455902428736021917665260286343334159154177649259/4248594250798211988957810911605800054343064472671404542117076078683674694000000000000 Ha/e | -113833245477320459042683564043466293272455902428736021917665260286343334159154177649259/177024760449925499539908787983575002264294353027975189254878169945153112250000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/CH3NO-quest_q0_s0_none | -4579009959067872039869392080660877978468086827377150568127525767458208305727709673/169160406167625162323546733769222847308171356867959874401037603671208000000000000 Ha/e | -4579009959067872039869392080660877978468086827377150568127525767458208305727709673/7048350256984381763481113907050951971173806536164994766709900152967000000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/CLiN-licn0_q0_s0_none | -3273383107028710224523392924199489522774060637/180858292694612841188554447536726000000000000 Ha/e | -3273383107028710224523392924199489522774060637/11303643293413302574284652971045375000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/CLiN-licn1_q0_s0_none | -1630014999488729930735064782631359357723472241/90429146347306420594277223768363000000000000 Ha/e | -1630014999488729930735064782631359357723472241/5651821646706651287142326485522687500000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/CLiN-licn2_q0_s0_none | -25983781203584345852575009752024305063974453183/1446866341556902729508435580293808000000000000 Ha/e | -25983781203584345852575009752024305063974453183/90429146347306420594277223768363000000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/CLiN-licn3_q0_s0_none | -25816506734746232063051942964594010221251581723/1446866341556902729508435580293808000000000000 Ha/e | -25816506734746232063051942964594010221251581723/90429146347306420594277223768363000000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/CLiN-licn4_q0_s0_none | -6387161546125211938831097407254869242767705841/361716585389225682377108895073452000000000000 Ha/e | -6387161546125211938831097407254869242767705841/22607286586826605148569305942090750000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/HN2O-bh76n2ohts_q0_s1_none | -7181531675801899917161605553/276986811898714500000000000 Ha/e | -7181531675801899917161605553/12042904865161500000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/HN3-w411_q0_s0_none | -16704607083724102711814814143879872098445724213/685842713514876715189701186256021500000000000 Ha/e | -16704607083724102711814814143879872098445724213/31174668796130759781350053920728250000000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/O3-ga30829_q0_s0_augccpcv5z | -787831863608934844901/26801293500000000000 Ha/e | -787831863608934844901/1116720562500000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/O3-ga30829_q0_s0_augccpcvqz | -787831863608934844901/26801293500000000000 Ha/e | -787831863608934844901/1116720562500000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |
| Molecule/O3-ga30829_q0_s0_none | -787831863608934844901/26801293500000000000 Ha/e | -787831863608934844901/1116720562500000000 | MOLECULE-IMS-ADAPTIVE-SMALL | ready, original continuum lower bound; independent full-spin replay |

### Noncollinear named finite-basis molecular lower bounds (2026-12-25 UTC)

Two strict improvements, ozone QZ and Roos water. Exact named spherical Gaussian basis only, independent analytic integral matrices and exact integer congruences. [Proof and replay](https://github.com/jjoshua2/open-problems/tree/4ca80f0e0a8e5814744a75f4c93b86114db94134/research/certified-polyatomic-finite-basis).

| QMBL instance | Certified physical lower energy | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Molecule/O3-ga30829_q0_s0_augccpcvqz | -125931827/12000000 Ha/e | -125931827/500000 | MOLECULE-NONCOLLINEAR-GAUSSIAN | ready, finite named Gaussian basis only; independent strict checks |
| Molecule/H2O-ge8915f_q0_s0_roosaugdzano | -43378103/5000000 Ha/e | -43378103/500000 | MOLECULE-NONCOLLINEAR-GAUSSIAN | ready, finite named Gaussian basis only; independent strict checks |

### First scalar ccECP/BFD atomic and molecular certificate coverage (2026-12-25 UTC)

55 previously unregistered IDs, 27 atoms and 28 molecules, using pinned standard PySCF decimal semilocal scalar parameter sets (historical identical data blobs), explicit valence charges and angular projector proof. Not all-electron bounds, not SOC/CPP or unspecified ECP variants, not established best literature results. All exact spectral replays and independent source/representative audit passed; full molecular checker must run with --verify-ECP. [Proof and independent audit](https://github.com/jjoshua2/open-problems/tree/4ca80f0e0a8e5814744a75f4c93b86114db94134/research/certified-scalar-ecp).

| QMBL instance | Certified physical lower energy | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Atom/Al_q0_s1_none_bfd | -27819913490700785765837137781/11761958981196355824000000000 Ha | -27819913490700785765837137781/11761958981196355824000000000 | ATOM-SCALAR-ECP-SCREEN | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Atom/Al_q0_s1_none_ccecp | -145883771830162763248111656503/61750284651280868076000000000 Ha | -145883771830162763248111656503/61750284651280868076000000000 | ATOM-SCALAR-ECP-SCREEN | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Atom/B_q0_s1_none_bfd | -351204456543070144414915609/110268365448715835850000000 Ha | -351204456543070144414915609/110268365448715835850000000 | ATOM-SCALAR-ECP-SCREEN | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Atom/B_q0_s1_none_ccecp | -9600859327766877945825529/3026974737807885690000000 Ha | -9600859327766877945825529/3026974737807885690000000 | ATOM-SCALAR-ECP-SCREEN | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Atom/Be_q0_s0_none_bfd | -105531644298389094253123937711/82333712868374490768000000000 Ha | -105531644298389094253123937711/82333712868374490768000000000 | ATOM-SCALAR-ECP-SCREEN | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Atom/Be_q0_s0_none_ccecp | -16320591556773920407816717/12784738023039517200000000 Ha | -16320591556773920407816717/12784738023039517200000000 | ATOM-SCALAR-ECP-SCREEN | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Atom/C_q0_s2_none_bfd | -26494391928273876549397727603/3970625034744940080000000000 Ha | -26494391928273876549397727603/3970625034744940080000000000 | ATOM-SCALAR-ECP-SCREEN | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Atom/C_q0_s2_none_ccecp | -410355851060170676918626861/62041016167889688750000000 Ha | -410355851060170676918626861/62041016167889688750000000 | ATOM-SCALAR-ECP-SCREEN | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Atom/Cl_q0_s1_none_bfd | -5851172388296523875861876477/330885419562078340000000000 Ha | -5851172388296523875861876477/330885419562078340000000000 | ATOM-SCALAR-ECP-SCREEN | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Atom/Cl_q0_s1_none_ccecp | -15247521289707163612715571/867896182457910400000000 Ha | -15247521289707163612715571/867896182457910400000000 | ATOM-SCALAR-ECP-SCREEN | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Atom/F_q0_s1_none_bfd | -2413747534773540355751491237/82721354890519585000000000 Ha | -2413747534773540355751491237/82721354890519585000000000 | ATOM-SCALAR-ECP-SCREEN | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Atom/F_q0_s1_none_ccecp | -28897306384714949354282934889/992656258686235020000000000 Ha | -28897306384714949354282934889/992656258686235020000000000 | ATOM-SCALAR-ECP-SCREEN | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Atom/Li_q0_s1_none_bfd | -196899/1000000 Ha | -196899/1000000 | ATOM-SCALAR-ECP-SCREEN | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Atom/Li_q0_s1_none_ccecp | -197359/1000000 Ha | -197359/1000000 | ATOM-SCALAR-ECP-SCREEN | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Atom/Mg_q0_s0_none_bfd | -12493979843985951438393212719/11761958981196355824000000000 Ha | -12493979843985951438393212719/11761958981196355824000000000 | ATOM-SCALAR-ECP-SCREEN | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Atom/Mg_q0_s0_none_ccecp | -96304534571071886554698373/90245209574396592000000000 Ha | -96304534571071886554698373/90245209574396592000000000 | ATOM-SCALAR-ECP-SCREEN | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Atom/N_q0_s3_none_bfd | -10782677024144131938836500183/907941312229412789781250000 Ha | -10782677024144131938836500183/907941312229412789781250000 | ATOM-SCALAR-ECP-SCREEN | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Atom/N_q0_s3_none_ccecp | -219393219773744575585332424637/18594638074458373934720000000 Ha | -219393219773744575585332424637/18594638074458373934720000000 | ATOM-SCALAR-ECP-SCREEN | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Atom/Na_q0_s1_none_bfd | -91301/500000 Ha | -91301/500000 | ATOM-SCALAR-ECP-SCREEN | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Atom/Na_q0_s1_none_ccecp | -46673/250000 Ha | -46673/250000 | ATOM-SCALAR-ECP-SCREEN | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Atom/O_q0_s2_none_bfd | -9977041686408829214767822601/518823606988235879875000000 Ha | -9977041686408829214767822601/518823606988235879875000000 | ATOM-SCALAR-ECP-SCREEN | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Atom/P_q0_s3_none_bfd | -273316171568523091047268637/35735118432454206062500000 Ha | -273316171568523091047268637/35735118432454206062500000 | ATOM-SCALAR-ECP-SCREEN | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Atom/P_q0_s3_none_ccecp | -626253375840783582494405779787/82333712868374490768000000000 Ha | -626253375840783582494405779787/82333712868374490768000000000 | ATOM-SCALAR-ECP-SCREEN | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Atom/S_q0_s2_none_bfd | -15855933477781815977205329837/1323541678248313360000000000 Ha | -15855933477781815977205329837/1323541678248313360000000000 | ATOM-SCALAR-ECP-SCREEN | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Atom/S_q0_s2_none_ccecp | -15759034048612598949221915177/1323541678248313360000000000 Ha | -15759034048612598949221915177/1323541678248313360000000000 | ATOM-SCALAR-ECP-SCREEN | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Atom/Si_q0_s2_none_bfd | -480643513135146949806359399/107205355297362618187500000 Ha | -480643513135146949806359399/107205355297362618187500000 | ATOM-SCALAR-ECP-SCREEN | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Atom/Si_q0_s2_none_ccecp | -3065924279223339885993675209/686114273903120756400000000 Ha | -3065924279223339885993675209/686114273903120756400000000 | ATOM-SCALAR-ECP-SCREEN | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Molecule/AlH-R3.11389_q0_s0_none_bfd | -254948323893573001128009248667392807897805431466836623/115050931961264505300481947708125719649926200000000000 Ha/e | -254948323893573001128009248667392807897805431466836623/28762732990316126325120486927031429912481550000000000 | MOLECULE-SCALAR-ECP-ANGULAR-ENVELOPE | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Molecule/AlH-R3.11389_q0_s0_none_ccecp | -13770657138114979801881379806897323204225367990317268649/5771203505948835725343094458007603666763865600000000000 Ha/e | -13770657138114979801881379806897323204225367990317268649/1442800876487208931335773614501900916690966400000000000 | MOLECULE-SCALAR-ECP-ANGULAR-ENVELOPE | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Molecule/BH3-cccbdbexp_q0_s0_none_bfd | -1001392503948068058435519411971421941042270310994861/201533548713857605947888118988619408768000000000000 Ha/e | -1001392503948068058435519411971421941042270310994861/33588924785642934324648019831436568128000000000000 | MOLECULE-SCALAR-ECP-ANGULAR-ENVELOPE | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Molecule/BH3-cccbdbexp_q0_s0_none_ccecp | -2316139880416490508857016663547315221953105882833673/436656022213358146220424257808675385664000000000000 Ha/e | -6948419641249471526571049990641945665859317648501019/218328011106679073110212128904337692832000000000000 | MOLECULE-SCALAR-ECP-ANGULAR-ENVELOPE | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Molecule/BeH2-cccbdbexp_q0_s0_none_bfd | -2143271558905855646896646442536872144166269871777167699/627304728907482144059032006305174311604768000000000000 Ha/e | -2143271558905855646896646442536872144166269871777167699/156826182226870536014758001576293577901192000000000000 | MOLECULE-SCALAR-ECP-ANGULAR-ENVELOPE | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Molecule/BeH2-cccbdbexp_q0_s0_none_ccecp | -245044909247610219792801230872723996123125328283743/67177849571285868649296039662873136256000000000000 Ha/e | -245044909247610219792801230872723996123125328283743/16794462392821467162324009915718284064000000000000 | MOLECULE-SCALAR-ECP-ANGULAR-ENVELOPE | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Molecule/CH4-g622e3f_q0_s0_none_bfd | -984963756736891485295978920935792748126258567581/121295445327414197113262176859646976000000000000 Ha/e | -984963756736891485295978920935792748126258567581/15161930665926774639157772107455872000000000000 | MOLECULE-SCALAR-ECP-ANGULAR-ENVELOPE | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Molecule/CH4-g622e3f_q0_s0_none_ccecp | -248405204822282805422210549426857022625466324187821/29232202323906821504296184623174921216000000000000 Ha/e | -248405204822282805422210549426857022625466324187821/3654025290488352688037023077896865152000000000000 | MOLECULE-SCALAR-ECP-ANGULAR-ENVELOPE | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Molecule/ClH-R2.40864_q0_s0_none_bfd | -330974952571771512111172270041846937922361527355423/75940177776236199342682479618900067072000000000000 Ha/e | -330974952571771512111172270041846937922361527355423/9492522222029524917835309952362508384000000000000 | MOLECULE-SCALAR-ECP-ANGULAR-ENVELOPE | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Molecule/ClH-R2.40864_q0_s0_none_ccecp | -25280561385153541550619257785080905781783747935548187/5239872266560297754645091093704104627968000000000000 Ha/e | -25280561385153541550619257785080905781783747935548187/654984033320037219330636386713013078496000000000000 | MOLECULE-SCALAR-ECP-ANGULAR-ENVELOPE | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Molecule/FH-R1.7325_q0_s0_none_bfd | -989521637043435882591953071333003035002178225249229/116928809295627286017184738492699684864000000000000 Ha/e | -989521637043435882591953071333003035002178225249229/14616101161953410752148092311587460608000000000000 | MOLECULE-SCALAR-ECP-ANGULAR-ENVELOPE | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Molecule/FH-R1.7325_q0_s0_none_ccecp | -996014319848866189886504252294873187461386282151629/116928809295627286017184738492699684864000000000000 Ha/e | -996014319848866189886504252294873187461386282151629/14616101161953410752148092311587460608000000000000 | MOLECULE-SCALAR-ECP-ANGULAR-ENVELOPE | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Molecule/H2O-cccbdbexp_q0_s0_none_bfd | -480501404209145250259409755563502039043473941613517/58464404647813643008592369246349842432000000000000 Ha/e | -480501404209145250259409755563502039043473941613517/7308050580976705376074046155793730304000000000000 | MOLECULE-SCALAR-ECP-ANGULAR-ENVELOPE | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Molecule/H2O-cccbdbexp_q0_s0_none_ccecp | -492216970706597360360280412371575635779465888167117/58464404647813643008592369246349842432000000000000 Ha/e | -492216970706597360360280412371575635779465888167117/7308050580976705376074046155793730304000000000000 | MOLECULE-SCALAR-ECP-ANGULAR-ENVELOPE | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Molecule/H2S-cccbdbexp_q0_s0_none_bfd | -1564129609097572598936935209513890516229792339041321/314392335993617865278705465622246277678080000000000 Ha/e | -1564129609097572598936935209513890516229792339041321/39299041999202233159838183202780784709760000000000 | MOLECULE-SCALAR-ECP-ANGULAR-ENVELOPE | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Molecule/H2S-cccbdbexp_q0_s0_none_ccecp | -333102423268476004363358679664874583561931419821413/62878467198723573055741093124449255535616000000000 Ha/e | -333102423268476004363358679664874583561931419821413/7859808399840446631967636640556156941952000000000 | MOLECULE-SCALAR-ECP-ANGULAR-ENVELOPE | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Molecule/H3N-cccbdbexp_q0_s0_none_bfd | -38260989546546352132238104026198071066575804713343/4677152371825091440687389539707987394560000000000 Ha/e | -38260989546546352132238104026198071066575804713343/584644046478136430085923692463498424320000000000 | MOLECULE-SCALAR-ECP-ANGULAR-ENVELOPE | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Molecule/H3N-cccbdbexp_q0_s0_none_ccecp | -39069701194756623980318447402846220256730621993343/4677152371825091440687389539707987394560000000000 Ha/e | -39069701194756623980318447402846220256730621993343/584644046478136430085923692463498424320000000000 | MOLECULE-SCALAR-ECP-ANGULAR-ENVELOPE | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Molecule/H3P-cccbdbexp_q0_s0_none_bfd | -36752305935862825610244413085518685119045160616353/6171816568386687579087268661606719232000000000000 Ha/e | -36752305935862825610244413085518685119045160616353/771477071048335947385908582700839904000000000000 | MOLECULE-SCALAR-ECP-ANGULAR-ENVELOPE | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Molecule/H3P-cccbdbexp_q0_s0_none_ccecp | -726263455391176375850196751904576478157108270512231/116928809295627286017184738492699684864000000000000 Ha/e | -726263455391176375850196751904576478157108270512231/14616101161953410752148092311587460608000000000000 | MOLECULE-SCALAR-ECP-ANGULAR-ENVELOPE | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Molecule/H4Si-cccbdbexp_q0_s0_none_bfd | -625381610573588751961236154107048818404873566324071/87696606971720464512888553869524763648000000000000 Ha/e | -625381610573588751961236154107048818404873566324071/10962075871465058064111069233690595456000000000000 | MOLECULE-SCALAR-ECP-ANGULAR-ENVELOPE | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Molecule/H4Si-cccbdbexp_q0_s0_none_ccecp | -644997949868662132955707827068807760010424420424071/87696606971720464512888553869524763648000000000000 Ha/e | -644997949868662132955707827068807760010424420424071/10962075871465058064111069233690595456000000000000 | MOLECULE-SCALAR-ECP-ANGULAR-ENVELOPE | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Molecule/HLi-R3.01392_q0_s0_none_bfd | -13321415415912548357655686169/8272135489051958500000000000 Ha/e | -13321415415912548357655686169/4136067744525979250000000000 | MOLECULE-SCALAR-ECP-ANGULAR-ENVELOPE | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Molecule/HLi-R3.01392_q0_s0_none_ccecp | -12313125216239155844379168419/8272135489051958500000000000 Ha/e | -12313125216239155844379168419/4136067744525979250000000000 | MOLECULE-SCALAR-ECP-ANGULAR-ENVELOPE | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Molecule/HMg-R3.26866_q0_s1_none_bfd | -1792928428145292293128308391315546697480023657746221473/1035458387651380547704337529373131476849335800000000000 Ha/e | -1792928428145292293128308391315546697480023657746221473/345152795883793515901445843124377158949778600000000000 | MOLECULE-SCALAR-ECP-ANGULAR-ENVELOPE | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Molecule/HMg-R3.26866_q0_s1_none_ccecp | -57069825721773715685496273064273494643242586262819/20153354871385760594788811898861940876800000000000 Ha/e | -57069825721773715685496273064273494643242586262819/6717784957128586864929603966287313625600000000000 | MOLECULE-SCALAR-ECP-ANGULAR-ENVELOPE | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Molecule/HNa-R3.56667_q0_s0_none_bfd | -19068544671008169867287971843/15882500138979760320000000000 Ha/e | -19068544671008169867287971843/7941250069489880160000000000 | MOLECULE-SCALAR-ECP-ANGULAR-ENVELOPE | ready, first coverage; pinned standard scalar ECP only; independent audit |
| Molecule/HNa-R3.56667_q0_s0_none_ccecp | -814419519038806349181832403/690543484303467840000000000 Ha/e | -814419519038806349181832403/345271742151733920000000000 | MOLECULE-SCALAR-ECP-ANGULAR-ENVELOPE | ready, first coverage; pinned standard scalar ECP only; independent audit |

### Joint cross-nuclear molecular attraction and occupancy-specific IMS (2026-12-25 UTC)

82 material improvements among 129 official all-electron cases, all 19 larger and 63 smaller polyatomics. Exact simultaneous attraction constraints and weighted nearest-star bounds; occupation-specific gradient penalties. 47 nonwins/tiny changes retained, independent exact full-spin and spectral replay, pinned comparator. [Proof and split archive](https://github.com/jjoshua2/open-problems/tree/f39f0905d481cbcd450f8048dbecc9c904409f9f/research/certified-molecular-ims-joint).

| QMBL instance | Certified physical lower energy | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Molecule/C10H8-g5c0a57_q0_s0_none | -107684004778327/3400000000000 Ha/e | -107684004778327/50000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C12H12O2-s22n22_q0_s0_none | -4707269645319997/100000000000000 Ha/e | -4707269645319997/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C2H2N4-quest_q0_s0_none | -276074380274327/10500000000000 Ha/e | -276074380274327/250000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C2H2O2-quest_q0_s0_none | -65413167307743/2500000000000 Ha/e | -196239501923229/250000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C2H4O4-s22n3_q0_s0_none | -684666522328967/24000000000000 Ha/e | -684666522328967/500000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C2H5-bh76c2h5ts_q0_s1_none | -3670884699741/200000000000 Ha/e | -62405039895597/200000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C2H6-bbmep02_q0_s0_none | -114116648235217/6000000000000 Ha/e | -342349944705651/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C2H6-bbmep03_q0_s0_none | -10706649401023/562500000000 Ha/e | -10706649401023/31250000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C2H6-bbmep04_q0_s0_none | -21658195227221/1125000000000 Ha/e | -21658195227221/62500000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C2H6-bbmep05_q0_s0_none | -112813012004683/6000000000000 Ha/e | -338439036014049/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C2H6-bbmep06_q0_s0_none | -27913456749859/1500000000000 Ha/e | -83740370249577/250000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C2H6-bbmep07_q0_s0_none | -340397206152019/18000000000000 Ha/e | -340397206152019/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C2H6-bbmep08_q0_s0_none | -69167606489453/3600000000000 Ha/e | -69167606489453/200000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C2H6-bbmep09_q0_s0_none | -336638446123277/18000000000000 Ha/e | -336638446123277/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C2H6-bbmep10_q0_s0_none | -2094254801573/112500000000 Ha/e | -2094254801573/6250000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C2H6-bbmep11_q0_s0_none | -334584211376239/18000000000000 Ha/e | -334584211376239/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C2H6-bbmep12_q0_s0_none | -110490966858971/6000000000000 Ha/e | -331472900576913/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C2H6-bbmep13_q0_s0_none | -55194616007027/3000000000000 Ha/e | -165583848021081/500000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C2H6-bbmep14_q0_s0_none | -2636338880681/144000000000 Ha/e | -2636338880681/8000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C2H6-bbmep15_q0_s0_none | -327260320530037/18000000000000 Ha/e | -327260320530037/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C2H6-bbmep16_q0_s0_none | -327309039759961/18000000000000 Ha/e | -327309039759961/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C2H6-bbmep17_q0_s0_none | -327756273272441/18000000000000 Ha/e | -327756273272441/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C2H6-bbmep18_q0_s0_none | -65326801083199/3600000000000 Ha/e | -65326801083199/200000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C2H6-bbmep19_q0_s0_none | -54422903108891/3000000000000 Ha/e | -163268709326673/500000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C2H6N2O2-s22n4_q0_s0_none | -143360273039809/4800000000000 Ha/e | -143360273039809/100000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C2H7N-bh76rkt19_q0_s2_none | -69690640264381/3250000000000 Ha/e | -69690640264381/125000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C4H6-g7e886a_q0_s0_augccpcvqz | -401690791290581/15000000000000 Ha/e | -401690791290581/500000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C4H6-g7e886a_q0_s0_none | -401690791290581/15000000000000 Ha/e | -401690791290581/500000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C4H6-quest_q0_s0_none | -107995434467957/5000000000000 Ha/e | -323986303403871/500000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C4H6-s22n16_q0_s0_none | -607483291423699/30000000000000 Ha/e | -607483291423699/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C4H8-s22n9_q0_s0_none | -327226671558203/16000000000000 Ha/e | -327226671558203/500000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C5H4O-quest_q0_s0_none | -157960880603281/6000000000000 Ha/e | -1105726164222967/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C5H8-bh76c5h8_q0_s0_none | -226428210949779/9500000000000 Ha/e | -226428210949779/250000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C5H8-bh76rkt22_q0_s0_none | -530969548002027/19000000000000 Ha/e | -530969548002027/500000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C6H6-gc44c45_q0_s0_none | -274811289909403/10500000000000 Ha/e | -274811289909403/250000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C6H6-ge81a97_q0_s0_none | -1100077592610811/42000000000000 Ha/e | -1100077592610811/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C6H6-quest_q0_s0_none | -718507394333/27343750000 Ha/e | -2155522182999/1953125000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C6H8O-s22n17_q0_s0_none | -389061387279079/13000000000000 Ha/e | -389061387279079/250000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C7H8-gd2029b_q0_s0_none | -137883664260501/5000000000000 Ha/e | -137883664260501/100000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C8H8N4O4-s22n13_q0_s0_none | -6359613516246417/116000000000000 Ha/e | -6359613516246417/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/C8H8N4O4-s22n5_q0_s0_none | -5207151647907321/116000000000000 Ha/e | -5207151647907321/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CCl4-g7491a7_q0_s0_none | -384851345389717/7400000000000 Ha/e | -384851345389717/100000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CH3Cl2-bh76clch3clcomp_q-1_s0_none | -47885987376873/1375000000000 Ha/e | -47885987376873/31250000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CH3Cl2-bh76clch3clts_q-1_s0_none | -148586555568357/4400000000000 Ha/e | -148586555568357/100000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CH3F2-bh76fch3fcomp_q-1_s0_none | -4296313463791/200000000000 Ha/e | -30074194246537/50000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CH3F2-bh76fch3fts_q-1_s0_none | -574752675720999/28000000000000 Ha/e | -574752675720999/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CH3NO-bbmep00_q0_s0_none | -292537823505451/12000000000000 Ha/e | -292537823505451/500000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CH3NO-bbmep01_q0_s0_none | -201084202486787/8000000000000 Ha/e | -603252607460361/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CH3NO-bbmep02_q0_s0_none | -296476525829293/12000000000000 Ha/e | -296476525829293/500000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CH3NO-bbmep03_q0_s0_none | -99033548594187/4000000000000 Ha/e | -297100645782561/500000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CH3NO-bbmep04_q0_s0_none | -6074467940957/240000000000 Ha/e | -6074467940957/10000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CH3NO-bbmep05_q0_s0_none | -299171472466477/12000000000000 Ha/e | -299171472466477/500000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CH3NO-bbmep06_q0_s0_none | -198707962684347/8000000000000 Ha/e | -596123888053041/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CH3NO-bbmep07_q0_s0_none | -71432663653937/3000000000000 Ha/e | -71432663653937/125000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CH3NO-bbmep08_q0_s0_none | -526647812709859/24000000000000 Ha/e | -526647812709859/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CH3NO-bbmep09_q0_s0_none | -177054851227043/8000000000000 Ha/e | -531164553681129/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CH3NO-bbmep10_q0_s0_none | -11033987433869/500000000000 Ha/e | -33101962301607/62500000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CH3NO-bbmep11_q0_s0_none | -300557959902469/12000000000000 Ha/e | -300557959902469/500000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CH3NO-bbmep12_q0_s0_none | -209059935713017/8000000000000 Ha/e | -627179807139051/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CH3NO-bbmep13_q0_s0_none | -120702145097039/4800000000000 Ha/e | -120702145097039/200000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CH3NO-bbmep14_q0_s0_none | -101892936252459/4000000000000 Ha/e | -305678808757377/500000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CH3NO-bbmep15_q0_s0_none | -606619462732853/24000000000000 Ha/e | -606619462732853/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CH3NO-bbmep16_q0_s0_none | -196221137212601/8000000000000 Ha/e | -588663411637803/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CH3NO-bbmep17_q0_s0_none | -193724591900901/8000000000000 Ha/e | -581173775702703/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CH3NO-bbmep18_q0_s0_none | -288627290394271/12000000000000 Ha/e | -288627290394271/500000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CH3NO-bbmep19_q0_s0_none | -143594554076941/6000000000000 Ha/e | -143594554076941/250000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CH3NO-quest_q0_s0_none | -610231121707919/24000000000000 Ha/e | -610231121707919/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CH5N-bh76rkt18_q0_s2_none | -106023341061019/6000000000000 Ha/e | -318070023183057/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CH5N-gbc120a_q0_s0_augccpcvqz | -357754862239753/18000000000000 Ha/e | -357754862239753/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CH5N-gbc120a_q0_s0_none | -357754862239753/18000000000000 Ha/e | -357754862239753/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CHF-quest_q0_s0_none | -13149217612133/640000000000 Ha/e | -13149217612133/40000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CHN-bh76hcnts_q0_s0_none | -136230198381223/7000000000000 Ha/e | -136230198381223/500000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CLiN-licn0_q0_s0_none | -33673569366499/2000000000000 Ha/e | -33673569366499/125000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CLiN-licn1_q0_s0_none | -16835770928157/1000000000000 Ha/e | -16835770928157/62500000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CLiN-licn2_q0_s0_none | -269353330554141/16000000000000 Ha/e | -269353330554141/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CLiN-licn3_q0_s0_none | -269310240413721/16000000000000 Ha/e | -269310240413721/1000000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/CLiN-licn4_q0_s0_none | -67315983838357/4000000000000 Ha/e | -67315983838357/250000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/HN2O-bh76n2ohts_q0_s1_none | -280358124358511/11500000000000 Ha/e | -280358124358511/500000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/HN3-w411_q0_s0_none | -126069148969101/5500000000000 Ha/e | -126069148969101/250000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/O3-ga30829_q0_s0_augccpcv5z | -76542473954713/3000000000000 Ha/e | -76542473954713/125000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/O3-ga30829_q0_s0_none | -76542473954713/3000000000000 Ha/e | -76542473954713/125000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |
| Molecule/O3-w411_q0_s0_none | -76030899043861/3000000000000 Ha/e | -76030899043861/125000000000 | MOLECULE-IMS-JOINT-NEAREST | ready, original continuum lower floor; independent exact replay |

### Ozone 5Z finite-basis screened-density lower bound (2026-12-25 UTC)

Named 543-orbital spherical Gaussian basis, scale-aware Boys intervals and independent strict alternate enclosures, 2,169,846 elementwise interval intersections. Both exact integer congruences pass; common lower endpoint. Does not certify continuum. [Proof archive](https://github.com/jjoshua2/open-problems/blob/3a6b9c77a37e8fffeffcebaad5ab3b59cfb08fe0/research/certified-polyatomic-finite-basis/ozone-5z.tar.gz).

| QMBL instance | Certified physical lower energy | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Molecule/O3-ga30829_q0_s0_augccpcv5z | -62975171/6000000 Ha/e | -62975171/250000 | MOLECULE-NONCOLLINEAR-GAUSSIAN-5Z | ready, finite named Gaussian basis only; independent strict checks |

### Stuttgart scalar ECP hydrides without CPP: first coverage (2026-12-25 UTC)

14 first-covered official hydride instances, exact historical PySCF Stuttgart parameter blob and explicit zero CPP. First-cell singular radial attraction controlled by rigorous kinetic reserve, angular projector lower envelope, exact valence nuclear-pair sums, independent radial replays for all 14 and independent representative CH4, LiH, MgH; no claim of accepted record or arbitrary pseudopotential variant. [Proof and independent audit](https://github.com/jjoshua2/open-problems/tree/5e3116593439bf6f8973ef161b68fabbcb96196c/research/certified-stuttgart-ecp).

| QMBL instance | Certified physical lower energy | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Molecule/AlH-R3.11389_q0_s0_none_stu | -720384625827231392643938610515375854845837052609087969/345152795883793515901445843124377158949778600000000000 Ha/e | -720384625827231392643938610515375854845837052609087969/86288198970948378975361460781094289737444650000000000 | MOLECULE-STU-ECP-RESERVE | ready, first coverage; named scalar CPP-free Stuttgart; exact independent audit |
| Molecule/BH3-cccbdbexp_q0_s0_none_stu | -8205281367896921212083025118113396210155105396093019/1309968066640074438661272773426026156992000000000000 Ha/e | -8205281367896921212083025118113396210155105396093019/218328011106679073110212128904337692832000000000000 | MOLECULE-STU-ECP-RESERVE | ready, first coverage; named scalar CPP-free Stuttgart; exact independent audit |
| Molecule/BeH2-cccbdbexp_q0_s0_none_stu | -53941960823409286200401952490279276477748977203737621477/14428008764872089313357736145019009166909664000000000000 Ha/e | -53941960823409286200401952490279276477748977203737621477/3607002191218022328339434036254752291727416000000000000 | MOLECULE-STU-ECP-RESERVE | ready, first coverage; named scalar CPP-free Stuttgart; exact independent audit |
| Molecule/CH4-g622e3f_q0_s0_none_stu | -4063973301022414170279234238067868809271956144059/400658405475272155622918926560755224000000000000 Ha/e | -4063973301022414170279234238067868809271956144059/50082300684409019452864865820094403000000000000 | MOLECULE-STU-ECP-RESERVE | ready, first coverage; named scalar CPP-free Stuttgart; exact independent audit |
| Molecule/ClH-R2.40864_q0_s0_none_stu | -12336749100708437502092809391500093645769120665139/1602633621901088622491675706243020896000000000000 Ha/e | -12336749100708437502092809391500093645769120665139/200329202737636077811459463280377612000000000000 | MOLECULE-STU-ECP-RESERVE | ready, first coverage; named scalar CPP-free Stuttgart; exact independent audit |
| Molecule/FH-R1.7325_q0_s0_none_stu | -386662488676522504024531006475019820290793255024893/36860573303725038317308541243589480608000000000000 Ha/e | -386662488676522504024531006475019820290793255024893/4607571662965629789663567655448685076000000000000 | MOLECULE-STU-ECP-RESERVE | ready, first coverage; named scalar CPP-free Stuttgart; exact independent audit |
| Molecule/H2O-cccbdbexp_q0_s0_none_stu | -26346284981858019689624094494798962461934062849979/2541930636861462739504016054189123584000000000000 Ha/e | -26346284981858019689624094494798962461934062849979/317741329607682842438002006773640448000000000000 | MOLECULE-STU-ECP-RESERVE | ready, first coverage; named scalar CPP-free Stuttgart; exact independent audit |
| Molecule/H2S-cccbdbexp_q0_s0_none_stu | -31537583363810887244201136143379774260540146264199/3686057330372503831730854124358948060800000000000 Ha/e | -31537583363810887244201136143379774260540146264199/460757166296562978966356765544868507600000000000 | MOLECULE-STU-ECP-RESERVE | ready, first coverage; named scalar CPP-free Stuttgart; exact independent audit |
| Molecule/H3N-cccbdbexp_q0_s0_none_stu | -2032216047349304623958025045511829028509700887001/203354450948917019160321284335129886720000000000 Ha/e | -2032216047349304623958025045511829028509700887001/25419306368614627395040160541891235840000000000 | MOLECULE-STU-ECP-RESERVE | ready, first coverage; named scalar CPP-free Stuttgart; exact independent audit |
| Molecule/H3P-cccbdbexp_q0_s0_none_stu | -417733746825400425494436063214769358784303687187867/36860573303725038317308541243589480608000000000000 Ha/e | -417733746825400425494436063214769358784303687187867/4607571662965629789663567655448685076000000000000 | MOLECULE-STU-ECP-RESERVE | ready, first coverage; named scalar CPP-free Stuttgart; exact independent audit |
| Molecule/H4Si-cccbdbexp_q0_s0_none_stu | -4807682686439019518717253845444100335248959391097/542067254466544681136890312405727656000000000000 Ha/e | -4807682686439019518717253845444100335248959391097/67758406808318085142111289050715957000000000000 | MOLECULE-STU-ECP-RESERVE | ready, first coverage; named scalar CPP-free Stuttgart; exact independent audit |
| Molecule/HLi-R3.01392_q0_s0_none_stu | -27040251468960254181621315713/16544270978103917000000000000 Ha/e | -27040251468960254181621315713/8272135489051958500000000000 | MOLECULE-STU-ECP-RESERVE | ready, first coverage; named scalar CPP-free Stuttgart; exact independent audit |
| Molecule/HMg-R3.26866_q0_s1_none_stu | -593834083051321832182488103819952515746347517208346111/345152795883793515901445843124377158949778600000000000 Ha/e | -593834083051321832182488103819952515746347517208346111/115050931961264505300481947708125719649926200000000000 | MOLECULE-STU-ECP-RESERVE | ready, first coverage; named scalar CPP-free Stuttgart; exact independent audit |
| Molecule/HNa-R3.56667_q0_s0_none_stu | -218033007892499713160017147/158825001389797603200000000 Ha/e | -218033007892499713160017147/79412500694898801600000000 | MOLECULE-STU-ECP-RESERVE | ready, first coverage; named scalar CPP-free Stuttgart; exact independent audit |
