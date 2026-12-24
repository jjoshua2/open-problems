# Direct finite 10×10 Hubbard coupling transfer

The new 10-period exact cyclotomic phase checker is reused byte-identically from ../lts_hubbard_ext36_L10/exact_finite.py. That package explains and verifies the exact rational radical proof, independently checked phase powers and comparisons to previous L4/6/8 certificates. The Hamiltonian is unshifted nearest-neighbor periodic Hubbard at t=1, 100 sites, 200 undirected bonds, Nup=Ndown=50, couplings U=4,6,8. The QMBL metadata and reference source blob SHA for each row are preserved. This is finite lower-bound research only, not new ground-state estimates or upper scores.

Numerical proposal method: all global PQG blocks plus minimal onsite and nearest-neighbor local moments, 33375+2351 variables, 417 equality rows, local block dimensions 14,14,4,4. No extra local operators or PH constraints. Reuse original moment enumeration/numerical solver from detochenko's #346726 (Apache-2.0 licensed, source located at ../lts_hubbard_comp346726/run.py, SHA256 81c854a1a2b8366886e8fab9fdfb29741f6e51c2f0d99dc7654ac549b664ee12). U4 warm-initializes from previous frozen U2 exact witness projected into a numerical PSD dual and zero primal, U6 and U8 from immediately previous same-geometry primal+dual ADMM state. No transfer is assumed to preserve a lower proof: each coupling's moment equality and Hamiltonian coefficients, residual, and Gram PSD losses are rebuilt and checked independently from its final selected dyadic dual.

Run as cloud CPU single-thread, 3GB virtual-address-space cap. No workstation GPU. batch.sh executes three cases with individual timeout and separate exact checks. The approximate solver screens every 400 steps; only the separately checked exact raw rational and downward six-decimal floor are evidence. Negative/weak proposals are preserved in solve logs and not promoted. Prior best floors are the strongest matching registry rows checked at start (registry blob b641922888c03a6adb7a0ec408395028f9a19fbb): −1.165818, −0.950956, −0.7360933333 for U4,U6,U8 respectively.

## Repeat

    cd lts_hubbard_L10_couplings
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    bash batch.sh
    python summarize.py
    # For saved-state exact replay, replace U and step by the selected row in bounds.csv.
    python exact_finite.py 10 U 50 minimal Ux_step.npz replay.json

## Results (all three distinct official rows improved)

| U/t | Prior strongest exact floor/site | New exact floor/site | Gain/site | Listed stochastic AFQMC/site | Solve s | Exact check s |
|---|---:|---:|---:|---:|---:|---:|
| 4 | -1.165818 | -0.919494 | 0.246324 | -0.8612 | 154.39 | 48.66 |
| 6 | -0.950956 | -0.723677 | 0.227279 | -0.6580 | 188.06 | 53.12 |
| 8 | -0.7360933333 | -0.586188 | 0.1499053333 | -0.5254 | 169.78 | 40.40 |

All raw Fractions, outward rational floors, exact residuals, and PSD Gram losses are preserved in U4_exact.json, U6_exact.json, U8_exact.json and bounds.csv. Every exact replay exited zero. Total elapsed batch ~658 s and maximum measured RSS 477100 KiB. Original numerical proposal sequence at 400 and 800 steps is preserved in each solve log, including rejected/worse candidates. All three selected final witnesses are Ux_800.npz. Earlier 400-step witness and state are also retained (not part of compact source archive). U8 budget was reduced from initial 1100 to 800 before U8 started; all three therefore use 800 steps exactly and identical method. The earlier L10 U2 result and proof remain separate and unchanged.

Independent exact replay from this directory:

    OPENBLAS_NUM_THREADS=1 python exact_finite.py 10 4 50 minimal U4_800.npz U4_replay.json
    OPENBLAS_NUM_THREADS=1 python exact_finite.py 10 6 50 minimal U6_800.npz U6_replay.json
    OPENBLAS_NUM_THREADS=1 python exact_finite.py 10 8 50 minimal U8_800.npz U8_replay.json

No external submissions or registry edits carried out by this research lane.
