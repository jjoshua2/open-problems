# Certified lower bounds: submission-ready registry

Last checked 2026-12-24 UTC. Owner: jjoshua2 research collaboration. This is the shared source of truth for **proved ground-energy lower bounds**, including superseded certificates. Waiting for QMBL to support a separate lower-bound field/category ([proposal #43](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/43)). None is an accepted QMBL lower-bound record yet. Do not enter a lower bound as a variational upper energy or mark it an exact ground state.

**60 distinct finite QMBL instances now have useful independently checked rigorous lower bounds:** 54 potential lower-bound submissions (48 Hubbard/t-J plus six pyrochlore), and six calibration cases with deterministic exact references. These are not 60 new records. All proofs are computational exact-arithmetic certificates with derivations, not Lean formalizations; proof checkers ran independently of candidate optimization. For each instance, the largest valid lower bound is the preferred submission. The commits below are deliberately pinned rather than linking mutable branch heads.

| QMBL instance | Certified physical lower E/site | QMBL storage total lower E | Method/proof key | Status |
|---|---:|---:|---|---|
| Hubbard/square_16_P_5_8 | -36327/25000 = -1.45308 t | -72654/3125 | HUB24W | ED calibration |
| Hubbard/square_16_P_7_8 | -32267/31250 = -1.032544 t | -258136/15625 | HUB24W | ED calibration |
| Hubbard/square_16_P_8_8 | -476/625 = -0.7616 t | -7616/625 | HUB24H | ED calibration |
| Hubbard/square_36_P_18_8 | -476/625 = -0.7616 t | -17136/625 | HUB24H | ready |
| Hubbard/square_64_P_25_8 | -238049/200000 = -1.190245 t | -238049/3125 | HUB24W | ready |
| Hubbard/square_64_P_28_8 | -32267/31250 = -1.032544 t | -1032544/15625 | HUB24W | ready |
| Hubbard/square_64_P_32_8 | -476/625 = -0.7616 t | -30464/625 | HUB24H | ready |
| Hubbard/square_100_P_50_8 | -476/625 = -0.7616 t | -1904/25 | HUB24H | ready |
| Hubbard/square_144_P_63_8 | -32267/31250 = -1.032544 t | -2323224/15625 | HUB24W | ready |
| Hubbard/square_144_P_72_8 | -476/625 = -0.7616 t | -68544/625 | HUB24H | ready |
| Hubbard/square_196_P_98_8 | -476/625 = -0.7616 t | -93296/625 | HUB24H | ready |
| Hubbard/square_256_P_106_8 | -2222789/2000000 = -1.1113945 t | -4445578/15625 | HUB24W | ready |
| Hubbard/square_256_P_108_8 | -1085111/1000000 = -1.085111 t | -4340444/15625 | HUB24W | ready |
| Hubbard/square_256_P_109_8 | -4287877/4000000 = -1.07196925 t | -4287877/15625 | HUB24W | ready |
| Hubbard/square_256_P_110_8 | -423531/400000 = -1.0588275 t | -847062/3125 | HUB24W | ready |
| Hubbard/square_256_P_111_8 | -4182743/4000000 = -1.04568575 t | -4182743/15625 | HUB24W | ready |
| Hubbard/square_256_P_112_8 | -32267/31250 = -1.032544 t | -4130176/15625 | HUB24W | ready |
| Hubbard/square_256_P_113_8 | -4077609/4000000 = -1.01940225 t | -4077609/15625 | HUB24W | ready |
| Hubbard/square_256_P_114_8 | -2012521/2000000 = -1.0062605 t | -4025042/15625 | HUB24W | ready |
| Hubbard/square_256_P_115_8 | -158899/160000 = -0.99311875 t | -158899/625 | HUB24W | ready |
| Hubbard/square_256_P_116_8 | -979977/1000000 = -0.979977 t | -3919908/15625 | HUB24W | ready |
| Hubbard/square_256_P_117_8 | -3867341/4000000 = -0.96683525 t | -3867341/15625 | HUB24W | ready |
| Hubbard/square_256_P_118_8 | -1907387/2000000 = -0.9536935 t | -3814774/15625 | HUB24W | ready |
| Hubbard/square_256_P_120_8 | -92741/100000 = -0.92741 t | -741928/3125 | HUB24W | ready |
| Hubbard/square_256_P_128_8 | -476/625 = -0.7616 t | -121856/625 | HUB24H | ready |
| Hubbard/square_1024_P_448_8 | -32267/31250 = -1.032544 t | -16520704/15625 | HUB24W | ready |
| tJ/square_18_P_h2_J0.4 | -198851/270000 = -0.7364851851851851 t | -198851/15000 | TJ3 | ED calibration |
| tJ/square_26_P_h2_J0.4 | -264673/390000 = -0.678648717948718 t | -264673/15000 | TJ3 | ED calibration |
| tJ/square_26_P_h4_J0.4 | -210283/260000 = -0.8087807692307692 t | -210283/10000 | TJ3 | ED calibration |
| tJ/square_64_P_h8_J0.4 | -121597/160000 = -0.75998125 t | -121597/2500 | TJ3 | ready |
| Hubbard/rectangular-12x16_192_P_84_8 | -32267/31250 = -1.032544 t | -3097632/15625 | HUB24W | ready |
| Hubbard/rectangular-14x16_224_P_98_8 | -32267/31250 = -1.032544 t | -3613904/15625 | HUB24W | ready |
| Hubbard/rectangular-16x32_512_P_224_8 | -32267/31250 = -1.032544 t | -8260352/15625 | HUB24W | ready |
| Hubbard/rectangular-4x12_48_P_21_8 | -32267/31250 = -1.032544 t | -774408/15625 | HUB24W | ready |
| Hubbard/rectangular-4x16_64_P_28_8 | -32267/31250 = -1.032544 t | -1032544/15625 | HUB24W | ready |
| Hubbard/rectangular-4x8_32_P_14_8 | -32267/31250 = -1.032544 t | -516272/15625 | HUB24W | ready |
| Hubbard/rectangular-6x16_96_P_42_8 | -32267/31250 = -1.032544 t | -1548816/15625 | HUB24W | ready |
| Hubbard/rectangular-6x32_192_P_84_8 | -32267/31250 = -1.032544 t | -3097632/15625 | HUB24W | ready |
| Hubbard/rectangular-6x48_288_P_120_8 | -33079/30000 = -1.1026333333333334 t | -198474/625 | HUB24W | ready |
| Hubbard/rectangular-6x48_288_P_126_8 | -32267/31250 = -1.032544 t | -4646448/15625 | HUB24W | ready |
| Hubbard/rectangular-6x48_288_P_132_8 | -721841/750000 = -0.9624546666666667 t | -4331046/15625 | HUB24W | ready |
| Hubbard/rectangular-6x64_384_P_168_8 | -32267/31250 = -1.032544 t | -6195264/15625 | HUB24W | ready |
| Hubbard/rectangular-8x16_128_P_56_8 | -32267/31250 = -1.032544 t | -2065088/15625 | HUB24W | ready |
| Hubbard/rectangular-8x24_192_P_84_8 | -32267/31250 = -1.032544 t | -3097632/15625 | HUB24W | ready |
| Hubbard/rectangular-8x32_256_P_112_8 | -32267/31250 = -1.032544 t | -4130176/15625 | HUB24W | ready |
| Hubbard/rectangular-8x48_384_P_176_8 | -721841/750000 = -0.9624546666666667 t | -5774728/15625 | HUB24W | ready |
| Hubbard/square_16_PA_8_8 | -476/625 = -0.7616 t | -7616/625 | HUB24H | ready |
| Hubbard/square_36_PA_18_8 | -476/625 = -0.7616 t | -17136/625 | HUB24H | ready |
| Hubbard/square_64_PA_32_8 | -476/625 = -0.7616 t | -30464/625 | HUB24H | ready |
| Hubbard/square_100_PA_50_8 | -476/625 = -0.7616 t | -1904/25 | HUB24H | ready |
| Hubbard/square_144_PA_72_8 | -476/625 = -0.7616 t | -68544/625 | HUB24H | ready |
| Hubbard/square_196_PA_98_8 | -476/625 = -0.7616 t | -93296/625 | HUB24H | ready |
| Hubbard/square_256_PA_128_8 | -476/625 = -0.7616 t | -121856/625 | HUB24H | ready |
| Hubbard/square_256_PA_107_8 | -4393011/4000000 = -1.09825275 t | -4393011/15625 | HUB24W | ready |
| Heisenberg/pyrochlore-2x2x3_48_P | −29971/50000 = −0.59942 S·S | −115.08864 (Pauli) | PY16 | ready |
| Heisenberg/pyrochlore-2x2x4_64_P | −29971/50000 = −0.59942 S·S | −153.45152 (Pauli) | PY16 | ready |
| Heisenberg/pyrochlore-2x2x6_96_P | −29971/50000 = −0.59942 S·S | −230.17728 (Pauli) | PY16 | ready |
| Heisenberg/pyrochlore-3x3x3_108_P | −29971/50000 = −0.59942 S·S | −258.94944 (Pauli) | PY16 | ready |
| Heisenberg/pyrochlore-2x4x6_192_P | −29971/50000 = −0.59942 S·S | −460.35456 (Pauli) | PY16 | ready |
| Heisenberg/pyrochlore-4x4x4_256_P | −29971/50000 = −0.59942 S·S | −613.80608 (Pauli) | PY16 | ready |

For the Hubbard/t-J table, t-J chemical-density means holes and Hubbard means total electron density. The Heisenberg certificate uses physical spin operators S=σ/2 with J=1. For the QMBL Pauli convention multiply by four, then by site count for the stored total. Only the six verified primitive FCC-cell identifiers above are covered; the larger conventional cells with similar-looking identifiers are not assumed equivalent.

## Full density and geometry transfer proof

[Exact table, metadata snapshot, verifier and all seven local witnesses](https://github.com/jjoshua2/open-problems/tree/52c28820daf1a7c1f53013afe9032b7f837339e2/research/certified-density-transfer), commit `52c28820daf1a7c1f53013afe9032b7f837339e2`. [Download machine-readable bounds.csv](https://github.com/jjoshua2/open-problems/blob/52c28820daf1a7c1f53013afe9032b7f837339e2/research/certified-density-transfer/bounds.csv). It includes all 56 inspected Hubbard/t-J rows with exact official source blob SHAs, each affine bound, exact total/site, strongest proof key, listed comparison type and exclusion reason. Run `python transfer.py` to regenerate the exact table offline, and `OPENBLAS_NUM_THREADS=1 python weighted_2x4_half.py` to reproduce the new half-filling local certificate. Earlier witness copies under proofs/ rerun independently. All weighted cover and AP seam gauge checks passed, and the table was independently reproduced byte-for-byte.

The table excludes one weak low-density case (cluster line inferior to the rigorously enclosed free-fermion kinetic bound) and one unconfirmed 50-site geometry. Those are documented in the CSV, not ready for submissions. For Hubbard, affine inequalities depend on electron density; for t-J on hole density. The cluster Hamiltonian sums all local translated orientations exactly, including tilted t-J geometries and antiperiodic signs in PA cells. Every local particle count is certified, so no assumption of uniform local density enters the proof. At each checked finite site count and density we take the largest valid affine bound; each result uses the same pinned underlying positivity certificate. No assumption about any thermodynamic phase follows.

### HUB24H — half-filling optimized weighted 2×4 (new)
 
Rigorous −476/625 = −0.7616 t/site at U/t=8 and density 1, improving the earlier weighted line −0.822276 at half filling. Signed reflection block PSD checks and exact orientation covering independently passed. See `weighted_2x4_half.py` and its output in the linked package. Because chemical potentials equal half the local U, the proof is particle-hole symmetric; the exact density transfer file evaluates the appropriate affine inequality. No new variational result.

## Proof and code registry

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

### PY16 — pyrochlore weighted five-tetrahedron star

- Six exact QMBL primitive cells listed above. S=1/2, nearest-neighbor S·S, J=1 antiferromagnet, periodic; no claim for untested geometries. Exact lower −29971/50000 S·S/site = −0.59942. Raw Pauli E/site lower = −29971/12500 = −2.39768.
- [Pinned code and proof](https://github.com/jjoshua2/open-problems/tree/37b5729c128f3d7b56ddce2715a85dd9fdd7a004/research/certified-lattice-bounds), commit `37b5729c128f3d7b56ddce2715a85dd9fdd7a004`. Run `OPENBLAS_NUM_THREADS=1 python pyrochlore_lower.py` (six geometry and local PSD checks), expected `certified lower bound -0.59942/site`. Each cluster contains 16 spins, five tetrahedra weights 3,1,1,1,1; bond coverage seven. Blocks by irreducible outer triplet spin, remaining high-spin sectors covered analytically. Exact integer Gram residual, independently rerun.
- `geometry_transfer.py` additionally tests geometry for stronger externally proposed certificates, but does **not** certify the external coefficients. Do not record their numerical claims as proved by our collaboration.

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
