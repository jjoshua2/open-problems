# Finite 12×12 half-filled Hubbard U2 minimal PQG lower proof

Actual QMBL Hubbard/square_144_P_72_2, live official blob c3da307f6bf16ad21799599e6bad4c3919129f4c: raw unshifted nearest-neighbor Hubbard t=1, U=2, 144 sites, 288 undirected bonds, periodic square torus, Nup=Ndown=72. No PH constraints. Pre-run live registry e466cf37fd220b61135a93a8ed823965dc124fa9, strongest prior −693187/500000=−1.386374/site. Listed stochastic AFQMC −168.749±0.007 total = −1.1718680556±0.0000486111/site, no listed variational score. Reference estimate is a comparison, not a strict deterministic ground-state certificate. This is finite lower-bound research, not a variational upper or thermodynamic extrapolation.

Exact checker byte-identical to previously validated L12 U4/U6/U8 (SHA ca15905c7afcb697aa47e4490ddeb2c136be919b0ad7cfaf83415a6702e87092): exact twelfth roots in basis (1,sqrt3)/2, integer square-root intervals, exact coefficient residuals and Gram PSD losses. Independent symbolic and hopping-spectrum controls at L4/6/8/10/12 preserved. Original transparent moment enumeration/numerical solver credited to detochenko #346726 (Apache-2.0), source ../lts_hubbard_comp346726/run.py SHA256 81c854a1a2b8366886e8fab9fdfb29741f6e51c2f0d99dc7654ac549b664ee12. Global PQG and minimal onsite/nearest-neighbor local moments retain all four block families; model 97286+3299 variables, 510 equalities, blocks14,14,4,4.

## Warm numerical continuation and time cap

Same-sector/geometry U4 800-step full numerical primal/dual warm, rho .03→.012 with Y and FY rescaled oldrho/newrho to preserve actual unscaled dual multipliers. Hamiltonian and EOM rebuilt for U2; no assumed exact transfer from U4. 400+400 planned; 400 completed and full state plus best candidate saved before second stage. 500/600 approximate primal continued falling to −1.199867 at600, but 470s solver wall cap stopped second stage (exit124) under concurrent workload. No 800 witness and no claim of 800 result. Best completed 400-step numerical candidate −1.2116302376513948, stopping repair32, 48 slightly worse; other inferior proposals and timeout evidence preserved. Max numerical RSS1689372KiB. Cold/warm geometry not conflated.

## Exact result

Packed 400 witness decoded and independently certified:

    -15551230542377827997314204568665/12834962327310822690154119954432

Safe outward rational −1211631/1000000/site = −1.211631, total −10904679/62500. Strict +0.174743/site over prior −1.386374, closing 81.46% of old gap to stochastic AFQMC. Exact checker147.94s, peak RSS856560KiB, exit0. Total 470s solver cap plus exact replay and pack approximately10.3min, one cloud CPU, 3GB virtual-address-space cap, no GPU or external changes.

## Packed exact checker inputs

Raw optimized 400 witness 11,052,594B, packed 5,557,142B (49.7% smaller). Pack stores exact integers Q=2^44, upper triangle of symmetric X only, full real/imag local F0–F3, mu. Decoder reproduces all quantized checker inputs bit-exactly (ten arrays verified with verify_pack.py), not every optimizer float. Exact replay used packed decoded witness itself. Original and packed hashes preserved, packed archive split into numbered byte chunks and reassembled byte-identically. Source/decoder/proof logs in compact archive separately from large witnesses.

    cd lts_hubbard_L12_U2_minimal
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python phase_control.py
    # Optional numerical regeneration (time cap may be required to select 400-step checkpoint):
    python solve_U2.py 2
    python pack_exact_witness.py pack L12_U2_400.npz L12_U2_packed_exact.npz
    python pack_exact_witness.py unpack L12_U2_packed_exact.npz replay_decoded.npz
    python verify_pack.py L12_U2_400.npz replay_decoded.npz
    python exact_finite.py 12 2 72 minimal replay_decoded.npz U2_replay.json

Saved packed witness replay only needs packed chunks reassembled, decoder, checker and original source; numerical initialization not needed. Full prior U4 state used only for regeneration. No registry/public changes by this lane.
