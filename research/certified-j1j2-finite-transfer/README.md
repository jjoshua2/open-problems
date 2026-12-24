# J1–J2 finite open/cylinder and improved periodic square bounds

Original independent finite embedding/combination audit of **existing** MAG and Heisenberg lower witnesses, not a fresh optimization, not a new wavefunction score. 22 official QMBL instances: 18 new coverage (17 O squares, one PO cylinder), four strictly improved already-registered periodic floors. Proof source MAG `jjoshua2/open-problems` commit `f35704a5112d7a7295f76b84851bd9cad778d885`, folder `research/proved-bounds/magnets`, seven exact original certificates pinned by raw Git blob identities in `mag_git_blobs.json`. Preserve their provenance and all prior versions. Independent replay passed every one of their eight PSD sectors (56 total); this revalidates the source cluster lower bounds, not a new optimizer. The compact metadata table `inputs.json` pins each of 22 exact official IDs and QMBL tree commit. Convention H=Σ NN S_i·S_j + J2 Σ diagonal S_i·S_j, J1=1; QMBL reports **Pauli totals** 4N×physical S·S/site. `bounds.csv` records all exact fractions, Pauli/site and total, comparison energy, source SHA, and prior floor for improvements. No accepted QMBL score claimed.

## 18 finite O/PO transfers

For each target coupling, we ran the pinned MAG exact integer checker on tori 16×16,20×20,24×24 and 8×32 as relevant (its `torus_check` compares the whole two-/four-spin average identity). The source local ground-state commutator terms vanish separately in each embedded patch's expectation of the parent finite-torus ground density. All translations and every rotated 36-site interaction halo are injective, independently verified; thus no unintended overlap invalidates the local operator or commutator. Rectangular 8×32 does not require 90° rotation as a global *torus symmetry*: we average rotated local operators, each with their own valid embedding and identical local spectrum; the exact combined finite operator identity is what is tested. The interactions at each rotated local patch map to actual isotropic square/diagonal bonds, with no halo alias. This justifies the parent torus lower bounds without asymptotic inference.

Average one finite O/PO ground density under global spin rotation (SU(2) twirl); internal exchange energies unchanged, one-site expectations ⟨S_i^a⟩=0. Tile four independent copies of a square OO density into 2L×2L P, or two copies of a cylinder periodic along x/open along y into 8×32 P. All parent bonds not inside a copy connect *distinct* independent tiles, so their expectation (including both diagonal orientations) is zero. Every internal original bond appears exactly once per tile; this is a finite variational state whose energy/site is identical to target ground density energy/site. Apply the proven parent finite lower. No claim that periodic and open energies are equal, no thermodynamic extrapolation. Exact enumerated undirected bond sets and seam checks:

| target→parent | NN internal/seam | NNN internal/seam |
|--|--:|--:|
| 8×8 OO→16×16 PP | 448/64 | 392/120 |
| 10×10 OO→20×20 PP | 720/80 | 648/152 |
| 12×12 OO→24×24 PP | 1056/96 | 968/184 |
| 8×16 PO→8×32 PP | 496/16 | 480/32 |

The source MAG exact floors in coupling order .2,.4,.5,.6,.7,.8 are −124013/200000, −551301/1000000, −528931/1000000, −526311/1000000, −282089/500000, −313827/500000. For .3 use strict affine midpoint H(.3)=(H(.2)+H(.4))/2 on same target finite cell, so lower midpoint −585683/1000000. New rows: 8×8 O at .2,.5,.8; 10×10 and 12×12 O each at .2,.3,.4,.5,.6,.7,.8; rectangular-8x16_128_PO_0.5. No unsupported boundary type or unverified geometry included.

## Four improved periodic rows

On 8×8 and 10×10 PP H(.1)=(H(0)+H(.2))/2. Use the exact finite H(0) folded witness (credited external LTS #277352, independently transferred to these finite sizes; prior `qmbl_shastry_transfer_audit/square_transfer_sweep.csv`, hash pinned) and MAG H(.2) on those exact tori, checked above. This proves new floors:

- `J1J2/square_64_P_0.1`: −273841887816382403/420482652012400000≈−.6512560898905, previous −.659987; gain .0087309101/site.
- `J1J2/square_100_P_0.1`: −1367472097978834483/2107109654476400000≈−.6489800353170, previous −.659987; gain .0110069647/site.

For 10×10 P and J2≥1, H(J2)=H(1)+(J2−1)H_diag. Apply MAG H(1) −768701/1000000 and the earlier original SQ16-4S-v2 square-local exact lower −1123447/1600000 to the actual diagonal graph. Independently replayed every projected PSD block of the pinned v2 witness (`diagonal_psd_replay.log`), then map each 4×4 patch (u,v)→(u+v,u−v) modulo 10, translate over **all 100 original sites**. Check patch injective, exact D4 shape equivalence of each pair-product gauge, disjoint pair supports, all signed product terms, and sum complete operator dictionary; the result is exactly 12q×the 200 distinct physical diagonal Pauli bonds, and every nonphysical term cancels. This handles both tilted sublattices; not equivalent to two ordinary 5×5 tori. Thus H_diag has the same proved per-site lower. New floors:

- `J1J2/square_100_P_1.2`: −1454611/1600000=−.909131875, previous −.914482; gain .005350125/site.
- `J1J2/square_100_P_1.5`: −17916451/16000000=−1.1197781875, previous −1.136186; gain .0164078125/site.

These are genuine finite lower-bound gains, not stronger than published Wang et al. numerical SDP targets at different couplings (arXiv:2604.01555 Table 10). No priority claim beyond improving this registry. All older lower bounds preserved in registry history.

## Replay

Package includes local byte-identical `mag/` checker sources and seven certificate JSON files from the pinned user repository (credit to MAG source), no built binaries. `transfer.py` checks each raw Git blob SHA before use, compiling existing `spins.cpp` via g++ with OpenMP as needed; NumPy/SciPy plus Python standard library. Run single-thread:
```
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -u transfer.py
```
Dependencies default to adjacent local proof directories `../qmbl_shastry_transfer_audit/square_transfer_sweep.csv` and `../qmbl_square_spin_bounds_v2/witness2.json`; override environment variables FOLDED_TABLE and DIAGONAL_WITNESS if archived under different paths. Both source hash pins and exact values checked in code. The folded and diagonal PSD checkers remain separate proof dependencies; v2 exact replay log included. Local results: `transfer.log` all 56 MAG blocks, geometry identities, 22 rows; `bounds.csv`. Initial metadata trailing newline mismatch and open single-letter axes bug rejected before completion; logs `initial_failed.log`, `geometry_initial_failed.log` retained (latter contains complete first MAG PSD and diagonal identity checks). These were fixed and final complete exact transfer passed. No external repository changes or public submissions.
