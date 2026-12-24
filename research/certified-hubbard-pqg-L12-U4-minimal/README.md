# Finite 12×12 half-filled Hubbard U=4 minimal PQG lower proof

Actual QMBL Hubbard/square_144_P_72_4, live source blob 6e621ec3058b105b3ba7d7848d4b5fb2ad229129: 144 sites, 288 undirected nearest-neighbor edges, periodic square lattice, t=1 and U=4, Nup=Ndown=72, no constant shift, no PH constraints. Pre-run live registry b5bd84f9f060b163249113136233f97a2e2abb8d strongest prior −1.169614/site. Listed stochastic AFQMC −123.95±0.02 total = −0.8607638889±0.000138889/site, no listed variational value. This is a new certified finite *lower* bound, not a variational upper, an exact ground-state estimate or thermodynamic limit claim.

## Exact phase extension

For twelfth roots, all cos/sin values are integer coefficients of (1,sqrt(3))/2. At angle π/6, cos=sqrt(3)/2 and sin=1/2, primitive twelfth root. Exact symbolic multiplication with sqrt(3)^2=3 reproduces all 12 powers of the explicit integer table and excludes smaller order. sqrt(3) enclosed by exact integer isqrt of 3*(2^50)^2. All phase sums in the checker use integer exponent addition before coefficient accumulation, exact residual enclosure and Gram PSD residual loss as in ../lts_hubbard_ext36_L10/README.md. Independent phase_control.py passed symbolic powers/intervals at L4/6/8/12, previous L10 four-component symbolic field and phase powers, and independently agreed with finite hopping matrix spectrum at all L4/6/8/10/12 (max L12 difference 1.15e−14, calibration only). Only added L12 phase table to exact checker; all lower algebra identical. The phase proof uses exact symbolic controls, not floating trig.

Original transparent moment enumeration and numerical solver credited to detochenko LeftToSolve #346726, original source ../lts_hubbard_comp346726/run.py SHA256 81c854a1a2b8366886e8fab9fdfb29741f6e51c2f0d99dc7654ac549b664ee12, Apache-2.0 license. Retains global PQG four block families and original minimal onsite/nearest-neighbor local moments, no extra operators. Distinct L12 geometry uses cold zero numerical primal/dual; no unverified transfer of L10 matrix or certificate. 400+400 steps, save full states before repair, select best numerical proposal after multiple repair stops; only exact checker proves bound.

## Feasibility and result

Model 97286 global variables (momentum two-body orbits plus stars), 3299 local variables, 510 equalities, local blocks14,14,4,4. Build56.07s, solver ready59.13s, solve total402.00s, peak RSS1689216KiB. 400-step numerical best −1.08031952, 800-step best −0.9724817275; later repair48 weaker than stop32. Exact independent reconstruction/checker completed210.15s, exact enumeration58.69s, peak RSS856536KiB, exit0. One cloud CPU with 3GB virtual-memory hard cap; total ~10.2min. No workstation GPU. Larger ext12 not attempted due computational cost.

Exact raw lower/site:

    -49927071726074822146835659274639/51339849309243290760616479817728

Safe outward rational −486241/500000 = −0.972482/site, total −4376169/31250. Strict +0.197132/site over prior −1.169614, 63.83% of old gap to stochastic AFQMC. All inferior repair attempts/checkpoints preserved. No official submission or external write.

## Reproduce

    cd lts_hubbard_L12_minimal
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python phase_control.py
    python solve_L12.py 4
    python exact_finite.py 12 4 72 minimal L12_U4_800.npz U4_replay.json

No external numerical initializer needed; saved-state exact replay needs only selected witness with checker and original source. Both cold numerical states and candidate witnesses are recorded in the manifest; compact archive excludes large binary files.
