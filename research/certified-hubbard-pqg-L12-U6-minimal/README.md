# Finite 12×12 half-filled Hubbard U6 minimal PQG lower proof

Actual QMBL Hubbard/square_144_P_72_6, live official blob 17f59ca69c9892acb761960f6ad09996d9e4cb47: unshifted nearest-neighbor Hubbard Hamiltonian t=1, U=6, 144 sites, 288 undirected bonds, periodic square torus, Nup=Ndown=72. No PH constraints. Live registry pre-run blob 0ecdc0995a271514610512c1de77f5667f4eb6b1, strongest prior −0.952854/site. Listed stochastic AFQMC −94.66±0.02 total = −0.6573611111±0.000138889/site, not a strict deterministic bound or variational result. This is a finite exact lower proof, not an exact ground-state estimate or thermodynamic-limit claim.

Exact checker is byte-identical to previously validated L12 U4 (SHA ca15905c7afcb697aa47e4490ddeb2c136be919b0ad7cfaf83415a6702e87092): exact twelfth-root Fourier coefficients (1,sqrt3)/2 and integer square-root interval, exact integer residual and PSD Gram losses. Independent symbolic phase tests and hopping calibration for L4/6/8/10/12 preserved in phase_control.py/log. Original source numerical solver and enumeration credited to detochenko #346726 (Apache-2.0) at ../lts_hubbard_comp346726/run.py SHA 81c854a1a2b8366886e8fab9fdfb29741f6e51c2f0d99dc7654ac549b664ee12. Same global PQG block families and minimal onsite/nearest-neighbor moment constraints. Local blocks14,14,4,4; 97286 global variables, 3299 local variables, 510 equalities.

## Numerical warm transfer

Same-size/same-sector U4 full 800-step numerical primal and dual are reused as initializer; numerical rho lowered from 0.03 to0.012 and stored Y,FY rescaled by oldrho/newrho to preserve the same unscaled dual multipliers. No assumed validity across different U. Rebuild Hamiltonian and exact EOM/objective for U6. 400+400 steps saved before repair, 400 candidate −0.729348693 and 800 candidate −0.725826285 (repair22 optimal; longer32/48 weaker), full states/checkpoints retained. Primal approximate −0.722179 at800, not a certificate. No causal speed claim without matched initializer/conditioning control.

## Exact result

Raw lower/site −9315955107114008270421852315043/12834962327310822690154119954432. Safe outward rational −725827/1000000/site. Total −6532443/62500. Strict gain +0.227027/site over prior −0.952854, closing 76.83% old gap to published AFQMC estimate. Numerical solve351.50s and peak RSS1689268KiB, exact check149.25s peak RSS856620KiB, both exit0. One CPU, hard3GB virtual-memory cap, ~8.35min total. No GPU or external submission.

## Reproduce/replay

    cd lts_hubbard_L12_U6_minimal
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python phase_control.py
    python solve_U6.py 6
    python exact_finite.py 12 6 72 minimal L12_U6_800.npz U6_replay.json

Regeneration depends on previous frozen U4 full numerical state in ../lts_hubbard_L12_minimal/L12_U4_state_800.npz; saved exact witness verification needs only checker, original transparent source, and selected L12_U6_800.npz. Compact archive contains source and logs; large witnesses/states independently hashed.
