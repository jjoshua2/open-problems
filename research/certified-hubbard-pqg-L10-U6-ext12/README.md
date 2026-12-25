# Half-filled finite 10×10 Hubbard U6 ext12 stronger lower bound

Actual QMBL Hubbard/square_100_P_50_6, official live source d9e5ce23b1d0379acae49acfad4c93f20772f2d6, 100 sites, 200 undirected nearest-neighbor bonds, periodic square torus, unshifted t=1 Hubbard U/t=6, Nup=Ndown=50. No PH constraints. Live registry pre-run blob 77ee1d061dc182908efc7cc71da63b8e718c3a96, strongest prior lower −0.723677/site (minimal PQG plus onsite/nearest local moments). Earlier pre-PQG −0.950956/site. Reference stochastic AFQMC −0.658±0.0002/site, prior listed VMC −0.655/site. These reference estimates are not new exact certificates.

Uses identical exact finite L10 Fourier/radical proof (1, sqrt5, sqrt(10−2sqrt5), sqrt(10+2sqrt5), exact integer root enclosures, integer coefficient accumulation, exact PSD Gram losses). Phase controls L4/6/8/10 and previous exact regression documented in ../lts_hubbard_ext36_L10. Checker source identical to previously verified ext12 U2/U4/doped lanes. Original transparent operator enumeration and approximate solver credited to detochenko #346726, archived at ../lts_hubbard_comp346726/run.py, SHA256 81c854a1a2b8366886e8fab9fdfb29741f6e51c2f0d99dc7654ac549b664ee12, Apache-2.0. Ext12 adds farther-site and ordered nearest-neighbor local operator pairs, retaining all global PQG. Model has 33375+69170 variables, 1357 equalities, local blocks 74,74,32,32.

## Warm numerical continuation

Numerical global primal taken from same-coupling U6 minimal state, global dual from projected U6 minimal full X. Local primal taken from same-geometry U4 ext12 final state. Local dual is half blend of old U4 ext12 reduced dual (rescaled to preserve original multipliers) and projected U6 minimal full dual matrices zero-padded to ext12 (assert old lists exact prefixes). Reduced numerical ADMM rho from 0.012 to 0.008 based on earlier U4 residual imbalance, but no matched control on this specific choice, so no speed/causal claim. All choices are numerical initializers only: fixed-sector constraints, new U6 objective and EOM, exact residual and Gram PSD loss independently rebuilt. 500+500 updates, save complete numerical states before repair. Test eight different repair stopping times and preserve inferior candidates/proposals in logs. At500 best proposal −0.71142404 (stop32); at1000 best −0.701325235 (stop22), longer repair32/48 worsened. Primal −0.696135 (approximate, NOT lower bound), residuals 3.6e−5 and 9.1e−5.

## Exact result

Raw exact lower/site:

    -208367888761739365353580417141669/297105609428491265975789813760000

Outward safe floor −701327/1000000/site = −0.701327, total −701327/10000. Strict improvement +0.022350/site over current minimal lower −0.723677, closes 34.03% of remaining gap relative to stochastic AFQMC; +0.249629/site vs earlier pre-PQG lower. Independent exact replay passed first attempt: 200.54 seconds, RSS1123380KiB, exit0. Solve 347.19 seconds, max RSS1975932KiB, exit0. Total approximately 9.1 minutes, one cloud CPU, 3GB virtual-address-space guard, no workstation GPU. No claim upper energy, exact ground state, thermodynamic limit, or official leaderboard acceptance.

## Independent replay and regeneration

    cd lts_hubbard_L10_U6_ext12
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python phase_control.py
    python solve_U6.py 6
    python exact_finite.py 10 6 50 ext12 ext12_U6_1000.npz U6_replay.json

Regeneration uses frozen U6 minimal saved state/witness and U4 ext12 final saved state in sibling prior directories. Saved-witness exact replay requires only the selected witness and exact checker with original source, not the initial optimizer states. Previous preliminary 500-step witness and both complete 500/1000 numerical states remain in this directory. All other artifacts in compact archive, large witnesses separate. No external writes.
