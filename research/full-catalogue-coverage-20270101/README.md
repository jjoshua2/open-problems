# Full official catalogue denominator reconciliation (read-only)

**Latest coverage reconciliation:** [02:43 UTC Jan 2 snapshot](CURRENT-SNAPSHOT-0243Z-20270102.md) — 1,868 active lower entries; 990 distinct explicit upper entries, all official catalogue IDs. [Previous 851-entry snapshot](CURRENT-SNAPSHOT-0149Z-20270102.md). [Previous 850-entry snapshot](CURRENT-SNAPSHOT-0026Z-20270102.md). [Previous 848-entry snapshot](CURRENT-SNAPSHOT-0017Z-20270102.md). [Previous 840-entry snapshot](CURRENT-SNAPSHOT-2345Z.md). [Previous 830-entry snapshot](CURRENT-SNAPSHOT-2310Z.md). [Previous 812-entry snapshot](CURRENT-SNAPSHOT-2248Z.md). Historical original check and construction triage below are retained unchanged.

At actual upstream main commit 05ae8fd7ab5a4e4baf336d4f658590397ecec1fc, root Git tree 86ca10a6c8e205fcbcbe39520b16657afa058248, exact data subtree c9e4979d006722847525e807a9d677a40ee1c1e0. Authorized GitHub REST GET through connector, recursive subtree response truncated=false, 1891 total entries including 20 model directories and three root-level metadata JSON files. Exactly 1868 blob paths of literal pattern data/<family>/<id>.json, all unique canonical IDs stripped .json. Root-level metadata excluded _checks.json, _cost_runs.json, _summary.json. Independent official data/_summary.json blob 286b4ac93dacfa464ffd5e5279c2e380280e1d29 at identical pinned commit reports instances=1868, confirming the denominator. Primary immutable URLs:
- https://api.github.com/repos/quantum-many-body-leaderboard/quantum-many-body-leaderboard/git/trees/c9e4979d006722847525e807a9d677a40ee1c1e0?recursive=1
- https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/blob/05ae8fd7ab5a4e4baf336d4f658590397ecec1fc/data/_summary.json

Current remote research-index 4953efcd419615e537a51f756f378137ec5c345b, root tree 4ddea5fd969ba89d3a3df69586063f9ea4a15119. Active lower CSV exact blob e4395ba78895d6d11bf948b81171e84b0e2b03a5 unchanged; progress snapshot fac5fd5f2f6fbaf105560c7a5308a90254aefaca previously locally verified. Full remote upper ledger ce867ca22a7313b90365f49e5c8dfce7c444f152 fetched in full at exact commit, 789753 characters. Match first-column exact canonical IDs after stripping literal ' historical' suffix, unique set, intersect official live tree. No prose mention expansion, no alias inference or eligibility retest. Before migration local upper blob9e1302bc7200a116eed2955549f6605ea54deeb7 counted620; now645 (25+) as expected. All 1474 progress and all 1676 lower IDs are contained in official live tree, no stale/nonlive canonical IDs. Current explicit upper overlaps active lower in 644 cases, one missing lower Hubbard/square_16_P_4_2. All645 explicit IDs are known official catalogue IDs by intersection. Tracked progress cohort includes 577 of those645;68 outside snapshot. Current explicit-upper count is not direct comparability count; no new scope reclassification.

| Family | Current official catalogue | Historical progress snapshot | Active lower | Explicit upper |
|---|---:|---:|---:|---:|
| Atom | 114 | 114 | 114 | 53 |
| BoseHubbard | 8 | 8 | 8 | 8 |
| HEG2D | 73 | 73 | 73 | 13 |
| HEG3D | 249 | 249 | 249 | 58 |
| Hchain | 248 | 204 | 204 | 15 |
| Heisenberg | 143 | 45 | 95 | 18 |
| Holstein | 33 | 29 | 33 | 33 |
| Hsheet | 3 | 3 | 3 | 0 |
| Hubbard | 225 | 119 | 195 | 33 |
| HubbardHolstein | 43 | 43 | 43 | 20 |
| Impurity | 12 | 8 | 12 | 5 |
| J1J2 | 152 | 97 | 102 | 15 |
| Kitaev | 7 | 0 | 7 | 0 |
| Molecule | 348 | 348 | 348 | 256 |
| QDot2D | 82 | 80 | 82 | 80 |
| ShastrySutherland | 29 | 9 | 9 | 0 |
| Solid | 11 | 11 | 11 | 0 |
| TFIsing | 41 | 24 | 41 | 11 |
| tJ | 33 | 10 | 33 | 13 |
| tV | 14 | 0 | 14 | 14 |
| TOTAL | 1868 | 1474 | 1676 | 645 |

The 1474 progress snapshot is definitively not full current catalogue. It is explicitly a previously stored OPEN-problem target snapshot: research/QMBL-official-maintainer-batch-2027-01-01/CATALOGUE-REFRESH.md Git 7a5bf84dc53288ff5a921be06b99605c67eb0ab5 says pinned Git catalogue update, not fresh live open/closed target snapshot; preserves existing targets/verifier support/previous values. library/from_clone.py docstring states new/closed open problems and values without result are not seen, builds targets directly from prior progress.csv; library/progress.py normally obtains live API https://qmbl.org/api/open-problems.json. The current LIVE open/closed contest subset count was not independently fetched by this review. Therefore do not claim all 1868 are currently open competition targets, nor claim current snapshot open-target count still1474. The current FULL official catalogue denominator is1868 for general upper/lower mathematical proof coverage.

Exactly192 official catalogue IDs lack an active lower registry row: Hchain44, Heisenberg48, Hubbard30, J1J2 50, ShastrySutherland20. This means missing active ledger rows, not that no historical proof exists. Full list for metadata-only migration triage:
- Hchain/chain_10_O_R1.2_sto6g
- Hchain/chain_10_O_R1.41729_sto6g
- Hchain/chain_10_O_R1.4_sto6g
- Hchain/chain_10_O_R1.51178_sto3g
- Hchain/chain_10_O_R1.6_sto6g
- Hchain/chain_10_O_R1.88973_sto6g
- Hchain/chain_10_O_R1.8_sto6g
- Hchain/chain_10_O_R1_sto6g
- Hchain/chain_10_O_R2.4_sto6g
- Hchain/chain_10_O_R2.83459_sto6g
- Hchain/chain_10_O_R2.8_sto6g
- Hchain/chain_10_O_R2_sto6g
- Hchain/chain_10_O_R3.2_sto6g
- Hchain/chain_10_O_R3.6_sto6g
- Hchain/chain_10_O_R3.77945_sto6g
- Hchain/chain_12_O_R1.51178_sto3g
- Hchain/chain_12_O_R1.88973_sto3g
- Hchain/chain_12_O_R1.8_sto6g
- Hchain/chain_12_O_R3.6_sto6g
- Hchain/chain_14_O_R1.51178_sto3g
- Hchain/chain_2_O_R0.94486_sto3g
- Hchain/chain_2_O_R1.13384_sto3g
- Hchain/chain_2_O_R1.3984_sto3g
- Hchain/chain_2_O_R1.70075_sto3g
- Hchain/chain_2_O_R2.26767_sto3g
- Hchain/chain_2_O_R2.83459_sto3g
- Hchain/chain_2_O_R3.77945_sto3g
- Hchain/chain_2_O_R4.72432_sto3g
- Hchain/chain_4_O_R1.51178_sto3g
- Hchain/chain_4_O_R1.8_sto6g
- Hchain/chain_4_O_R3.6_sto6g
- Hchain/chain_6_O_R1.51178_sto3g
- Hchain/chain_6_O_R1.8_sto6g
- Hchain/chain_6_O_R2.83459_sto6g
- Hchain/chain_6_O_R2_sto3g
- Hchain/chain_6_O_R3.6_sto6g
- Hchain/chain_6_O_R3_ccpvdz
- Hchain/chain_6_O_R3_sto3g
- Hchain/chain_8_O_R1.51178_sto3g
- Hchain/chain_8_O_R1.8_sto6g
- Hchain/chain_8_O_R2.83459_sto6g
- Hchain/chain_8_O_R2_sto3g
- Hchain/chain_8_O_R3.6_sto6g
- Hchain/chain_8_O_R3_sto3g
- Heisenberg/chain_12_P
- Heisenberg/chain_16_P
- Heisenberg/chain_200_O
- Heisenberg/chain_200_P
- Heisenberg/chain_20_O
- Heisenberg/chain_20_P
- Heisenberg/chain_24_P
- Heisenberg/chain_8_P
- Heisenberg/kagome-15_15_P
- Heisenberg/kagome-18a_18_P
- Heisenberg/kagome-21_21_P
- Heisenberg/kagome-24_24_P
- Heisenberg/kagome-27a_27_P
- Heisenberg/kagome-27b_27_P
- Heisenberg/kagome-2x2_12_P
- Heisenberg/kagome-2x3_18_P
- Heisenberg/kagome-30_30_P
- Heisenberg/kagome-33_33_P
- Heisenberg/kagome-36a_36_P
- Heisenberg/kagome-36b_36_P
- Heisenberg/kagome-36c_36_P
- Heisenberg/kagome-36d_36_P
- Heisenberg/kagome-39a_39_P
- Heisenberg/kagome-39b_39_P
- Heisenberg/kagome-42a_42_P
- Heisenberg/kagome-42b_42_P
- Heisenberg/kagome-4x4_48_P
- Heisenberg/pyrochlore-2x2x2_32_P
- Heisenberg/rectangular-10x20_200_PO
- Heisenberg/rectangular-12x24_288_PO
- Heisenberg/rectangular-14x28_392_PO
- Heisenberg/rectangular-16x32_512_PO
- Heisenberg/rectangular-18x36_648_PO
- Heisenberg/rectangular-20x40_800_PO
- Heisenberg/rectangular-24x48_1152_PO
- Heisenberg/rectangular-32x64_2048_PO
- Heisenberg/rectangular-48x96_4608_PO
- Heisenberg/rectangular-64x128_8192_PO
- Heisenberg/rectangular-6x8_48_P
- Heisenberg/rectangular-8x16_128_PO
- Heisenberg/shuriken_24_P
- Heisenberg/square_38_P
- Heisenberg/square_40_P
- Heisenberg/square_50_P
- Heisenberg/star-2x2_24_P
- Heisenberg/triangular_16_P
- Heisenberg/triangular_36_P
- Heisenberg/triangular_48_P
- Hubbard/chain_14_P_4_1.66810054
- Hubbard/chain_14_P_4_2.15443469
- Hubbard/chain_14_P_4_2.7825594
- Hubbard/chain_14_P_4_3.59381366
- Hubbard/chain_14_P_4_4.64158882
- Hubbard/chain_14_P_4_7.74263683
- Hubbard/chain_4_O_2_4
- Hubbard/square_16_P_4_0.1
- Hubbard/square_16_P_4_0.6
- Hubbard/square_16_P_4_1
- Hubbard/square_16_P_4_10
- Hubbard/square_16_P_4_2.15
- Hubbard/square_16_P_4_2
- Hubbard/square_16_P_4_3.5981
- Hubbard/square_16_P_4_3.6
- Hubbard/square_16_P_4_4
- Hubbard/square_16_P_4_6
- Hubbard/square_16_P_4_7.74264
- Hubbard/square_16_P_4_7.75
- Hubbard/square_16_P_4_8
- Hubbard/square_16_P_5_10
- Hubbard/square_16_P_5_2.15
- Hubbard/square_16_P_5_2.1544
- Hubbard/square_16_P_5_2
- Hubbard/square_16_P_5_3.5981
- Hubbard/square_16_P_5_3.6
- Hubbard/square_16_P_5_4
- Hubbard/square_16_P_5_6
- Hubbard/square_16_P_5_7.74264
- Hubbard/square_16_P_5_7.75
- J1J2/rectangular-4x6_24_P_0.5
- J1J2/square_16_P_0.05
- J1J2/square_16_P_0.1
- J1J2/square_16_P_0.15
- J1J2/square_16_P_0.2
- J1J2/square_16_P_0.3
- J1J2/square_16_P_0.35
- J1J2/square_16_P_0.4
- J1J2/square_16_P_0.45
- J1J2/square_16_P_0.48
- J1J2/square_16_P_0.52
- J1J2/square_16_P_0.6
- J1J2/square_16_P_0.7
- J1J2/square_16_P_0.75
- J1J2/square_16_P_0.85
- J1J2/square_16_P_0.9
- J1J2/square_16_P_0.95
- J1J2/square_16_P_1.0
- J1J2/square_36_P_0.1
- J1J2/square_36_P_0.2
- J1J2/square_36_P_0.3
- J1J2/square_36_P_0.35
- J1J2/square_36_P_0.4
- J1J2/square_36_P_0.45
- J1J2/square_36_P_0.48
- J1J2/square_36_P_0.5
- J1J2/square_36_P_0.52
- J1J2/square_36_P_0.55
- J1J2/square_36_P_0.6
- J1J2/square_36_P_0.65
- J1J2/square_36_P_0.7
- J1J2/square_36_P_0.8
- J1J2/square_36_P_0.9
- J1J2/square_36_P_1.2
- J1J2/square_36_P_1.5
- J1J2/square_36_P_1
- J1J2/square_40_P_0.1
- J1J2/square_40_P_0.2
- J1J2/square_40_P_0.3
- J1J2/square_40_P_0.4
- J1J2/square_40_P_0.5
- J1J2/square_40_P_0.55
- J1J2/square_40_P_0.6
- J1J2/square_40_P_0.65
- J1J2/square_40_P_0.7
- J1J2/square_40_P_0.8
- J1J2/square_40_P_0.9
- J1J2/square_40_P_1
- J1J2/triangular_36_P_0.125
- J1J2/triangular_48_P_0.125
- ShastrySutherland/square-tilted_32_P_J0.677244_Jd1
- ShastrySutherland/square-tilted_32_P_J0.677246_Jd1
- ShastrySutherland/square-tilted_32_P_J0.677248_Jd1
- ShastrySutherland/square-tilted_32_P_J0.67724_Jd1
- ShastrySutherland/square-tilted_32_P_J0.6772_Jd1
- ShastrySutherland/square-tilted_32_P_J0.6773_Jd1
- ShastrySutherland/square-tilted_32_P_J0.6775_Jd1
- ShastrySutherland/square-tilted_32_P_J0.6778_Jd1
- ShastrySutherland/square-tilted_32_P_J0.677_Jd1
- ShastrySutherland/square-tilted_32_P_J0.68_Jd1
- ShastrySutherland/square-tilted_32_P_J0.7_Jd1
- ShastrySutherland/square_16_P_J0.7_Jd1
- ShastrySutherland/square_36_P_J0.5_Jd1
- ShastrySutherland/square_36_P_J0.66697792_Jd1
- ShastrySutherland/square_36_P_J0.67441_Jd1
- ShastrySutherland/square_36_P_J0.675_Jd1
- ShastrySutherland/square_36_P_J0.68_Jd1
- ShastrySutherland/square_36_P_J0.7_Jd1
- ShastrySutherland/square_36_P_J0.85_Jd1
- ShastrySutherland/square_36_P_J0.8_Jd1

No target physics, reservation, repository/public write, or costly clone occurred. Recommend new complete catalogue coverage report keyed to immutable official data tree and separate open-target tracking lane to avoid denominator conflation.

## Full canonical source-manifest and reusable constructor triage
Manifest consists of four sequential UTF-8 CSV parts, first header only, exact source blob per ID and progress/lower/upper flags, sorted canonical ID, total 1868 rows. Concatenate in order (no additional separator). Part hashes:
- original manifest part 1 (concatenated in catalogue.csv): 500 records, 36110 bytes, SHA256 ef156bcb88e8ef5df7c13a5fc789cbcebdbd7436efb7ee3e345587f19cea6582
- original manifest part 2 (concatenated in catalogue.csv): 500 records, 38546 bytes, SHA256 997f0227aadbc5904cf04cbf1436053cd895cc44db3a089c67e9f93b21c9d221
- original manifest part 3 (concatenated in catalogue.csv): 500 records, 38533 bytes, SHA256 b1042042fb5f61eb9ed960cb8a9868dcbc562517957c40d484596991b4477015
- original manifest part 4 (concatenated in catalogue.csv): 368 records, 28984 bytes, SHA256 ef2f9e0725dd8b975b14ff4e2ed79a016c131ba6e9365cfa397b9d315f39bb7a

Missing lower IDs are listed above in family-sorted order, source hash for each in these parts. No proof arithmetic performed. Source-only constructor triage, not a proof of transfer:
- Hchain 44: all open N2–14, STO-3G/STO-6G and one cc-pVDZ; R in .94486–4.72432. Ten exact same N/R existing continuum-basis-none IDs (list below) are the highest-confidence prospective subspace transfer via active HC-CONTINUUM-SMEAR or HC-CONTINUUM-SPACING-CHORD24, subject to literal nuclear positions, units, spin and projected subspace check. For other 34, same continuum-smear constructor may apply without Gaussian reconstruction if full geometry verified; sharper HC-STO6G-DENSE / HC-GAUSSIAN-ROWWISE or RANGE named-basis methods require literal basis revalidation.
  - Hchain/chain_10_O_R1.2_sto6g ← Hchain/chain_10_O_R1.2_none
  - Hchain/chain_10_O_R1.4_sto6g ← Hchain/chain_10_O_R1.4_none
  - Hchain/chain_10_O_R1.6_sto6g ← Hchain/chain_10_O_R1.6_none
  - Hchain/chain_10_O_R1.8_sto6g ← Hchain/chain_10_O_R1.8_none
  - Hchain/chain_10_O_R1_sto6g ← Hchain/chain_10_O_R1_none
  - Hchain/chain_10_O_R2.4_sto6g ← Hchain/chain_10_O_R2.4_none
  - Hchain/chain_10_O_R2.8_sto6g ← Hchain/chain_10_O_R2.8_none
  - Hchain/chain_10_O_R2_sto6g ← Hchain/chain_10_O_R2_none
  - Hchain/chain_10_O_R3.2_sto6g ← Hchain/chain_10_O_R3.2_none
  - Hchain/chain_10_O_R3.6_sto6g ← Hchain/chain_10_O_R3.6_none
- Heisenberg 48: eight periodic/open chains N8–200, 19 kagome variants N12–48, pyrochlore P32, multiple rectangular P/PO N48–8192, shuriken P24, tilted squares N38/40/50, star P24, triangular P16/36/48. Existing active SOS-W-OPEN-STRICT38, SOS-W-STRICT70, ENT16K-CORRECTED, ENT18, HEIS-FINITE-PATH4 and genuine literal graph constructors may transfer only with correct edge, seam, periodic quotient and exact spin/Pauli units. Simple universal sum of local bond spectral floors gives robust coarse complete starting point before tighter certificates; graph source and negative controls mandatory. No assumption that a named kagome size uniquely determines connectivity.
- Hubbard 30: six periodic chain14 fixed4+4 U1.66810054–7.74263683, one O4 fixed2+2 U4, P16 square fixed4+4 or5+5, U .1–10. Active HUB-RANGE-2/HUB-RANGE, FSOS/FSOS-W, prior P14 and square16 finite proof infrastructure can be reused prospectively. Repulsive U positive, literal NN/t/sign/sector validate; analytic Pauli dispersion kinetic floor plus D≥0 is robust on correctly matched torus, open O4 separate. Preserve source exact decimal U values and distinguish near-identical but not equal couplings, no copied restricted lower.
- J1J2 50: one rectangular P24 J=.5, P16/P36/P40 square coupling grids .05–1.5 and two triangular P36/P48 J=.125. Active SOS-W-STRICT70/SOS-W-OPEN-STRICT38, SOS, SOS-R, SOS-O and exact spin graph constructions reusable only after actual NN and NNN lists, multiplicities, seams, and coefficient convention validated. Local bond spectral lower always valid with literal graph and correct positive coefficients; tighter weighted-cover proof may transfer. Literal official square36 P1 and P1.0 both occur as canonical IDs; treat physical duplicate only after strict identical JSON Hamiltonian check, count both official rows if genuine canonical source aliases, no duplicate science.
- ShastrySutherland 20: tilted P32 near J=.677–.7 (including close decimal variants), square P16 J=.7, square P36 J=.5–.85, Jd1 throughout. Active ENT-CORRECTED shastry8_15, shastry7_15, finite64 transfer are models of exact guarded proof; dimer/triangle lower construction or literal bond spectral floor potentially applies. Do not transfer older ENT withdrawn libm proofs. Every actual tilted quotient graph edge/dimer and physical units must be independently checked; J and Jd precise decimal values fixed. New endpoints require separate reserved proof lane.


## Root public open-target API verification

Direct live https://qmbl.org/api/open-problems.json read Jan 1 2027, `built` 2027-01-01, raw response SHA256 4a574f1205d664f2e2bcef70faa38e13fb1878fd00c2494f9b76406dc03c8582. Exactly 1474 unique targets, all identical to the snapshot progress.csv set, and 169 API entries. Thus the progress snapshot is current for the open-target cohort; full catalogue 1868 is a distinct universe. All 1474 open targets have active lower floors, 577 explicit upper records; additional full catalogue missing lower 192. Do not replace the open-target progress denominator with the full catalogue. This is a recorded snapshot, not a proof of future catalogue completeness.
