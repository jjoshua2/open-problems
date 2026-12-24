# Finite 12×12 half-filled Hubbard U8 minimal PQG lower proof

Actual QMBL Hubbard/square_144_P_72_8, live official blob f54320ca2322bba162ada0303b7dea227e773e62: raw unshifted nearest-neighbor Hubbard t=1, U=8, 144 sites, 288 undirected bonds, periodic square torus, Nup=Ndown=72. No PH constraints. Pre-run live registry 4b70c3dae88444b71a5f7d8307c0e86c448c137d, strongest prior −55207/75000≈−0.7360933333/site. Listed stochastic AFQMC −75.54±0.02 total = −0.5245833333±0.000138889/site, best VMC −75.5136 total = −0.5244/site. These are comparison estimates, not this proof; no new variational upper or exact ground-state claim.

Exact checker byte-identical to validated L12 U4/U6 (SHA ca15905c7afcb697aa47e4490ddeb2c136be919b0ad7cfaf83415a6702e87092): exact twelfth roots in basis (1,sqrt3)/2, integer square-root interval, exact coefficient residuals and Gram PSD losses. Independent symbolic and adjacency controls L4/6/8/10/12 preserved. Original transparent moment enumeration/numerical solver attributed to detochenko #346726, Apache-2.0 license, source ../lts_hubbard_comp346726/run.py SHA256 81c854a1a2b8366886e8fab9fdfb29741f6e51c2f0d99dc7654ac549b664ee12. Global PQG and minimal onsite/nearest-neighbor local moments, model 97286+3299 variables, 510 equalities, blocks14,14,4,4.

## Warm numerical continuation

Initialize from completed U6 same-geometry/same-sector 800-step full numerical state. Rescale Y and FY by oldrho/newrho when numerical rho .012→.008 to retain unscaled dual multipliers. No assumed exact transfer across U. Rebuild actual U8 Hamiltonian/EOM/sector. 400+400 updates, full states saved; best numeric proposal at400 −0.5887579568, at800 −0.5869791040 (repair22 optimal; 32/48 weaker), approximate primal −0.58472659 at800. All weaker candidates preserved. No matched numerical-conditioning ablation, so no causal speed claim.

## Exact result

Raw exact lower/site:

    -60270854651715385658797516255259/102679698618486581521232959635456

Safe outward −29349/50000/site = −0.586980, total −264141/3125. Strict gain +0.149113333/site over prior, closes 70.50% of former gap to listed stochastic AFQMC. Numerical solve412.72s, RSS1689372KiB; exact proof on decoded packed witness194.42s, RSS856764KiB, both exit0. One cloud CPU, hard3GB virtual-memory cap, total ~10.2min, no GPU or external writes.

## Lossless packed exact checker inputs

Raw optimized witness 10,941,499B; packed 5,636,100B (48.5% smaller). pack_exact_witness.py stores exact dyadic integers Q=2^44, only upper triangle of symmetric X, full quantized real/imaginary local F0–F3 and mu. Decode is *exact as integer input to checker*, not lossless reconstruction of all floating optimizer values. verify_pack.py tested all ten quantized arrays bit-identical between original and decoded. Authoritative exact replay above used decoded witness itself, not original numerical file; no dropped optimizer information enters checker. Raw and packed hashes in manifest. The packed file is split into numbered byte chunks for optional archive transfer; concatenation tested against original packed SHA. Decoder available in this folder.

    cd lts_hubbard_L12_U8_minimal
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python phase_control.py
    python solve_U8.py 8
    python pack_exact_witness.py pack L12_U8_800.npz L12_U8_packed_exact.npz
    python pack_exact_witness.py unpack L12_U8_packed_exact.npz replay_decoded.npz
    python verify_pack.py L12_U8_800.npz replay_decoded.npz
    python exact_finite.py 12 8 72 minimal replay_decoded.npz U8_replay.json

Saved-state replay requires packed file, decoder, checker, and original source, not raw optimizer or initialization. Regeneration uses previous frozen U6 full numerical state. No new official record claim, submission or registry edit performed here.
