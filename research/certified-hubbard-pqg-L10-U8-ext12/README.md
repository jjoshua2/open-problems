# Half-filled finite 10×10 Hubbard U8 ext12 stronger lower bound

Actual QMBL Hubbard/square_100_P_50_8, official live source 29dd0f507018e8768be9d37cad9b10a8a5cf1480, 100 sites, 200 undirected nearest-neighbor bonds, periodic square torus, unshifted t=1 Hubbard U/t=8, Nup=Ndown=50. No PH constraints. Live registry pre-run blob 17b927d844330c9dc445431aeb5f9b9a006295c0, strongest prior lower −0.586188/site (minimal PQG plus onsite/nearest local moments). Earlier pre-PQG −0.7360933333/site. Reference stochastic AFQMC −0.5254±0.0003/site, best listed VMC −0.52492/site. These reference estimates are not new exact certificates.

Uses identical exact finite L10 Fourier/radical proof (1, sqrt5, sqrt(10−2sqrt5), sqrt(10+2sqrt5), exact integer root enclosures, integer coefficient accumulation, exact PSD Gram losses). Phase controls L4/6/8/10 and previous exact regression documented in ../lts_hubbard_ext36_L10. Checker source identical to previously verified ext12 U2/U4/U6/doped lanes. Original transparent operator enumeration and approximate solver credited to detochenko #346726, archived at ../lts_hubbard_comp346726/run.py, SHA256 81c854a1a2b8366886e8fab9fdfb29741f6e51c2f0d99dc7654ac549b664ee12, Apache-2.0. Ext12 adds farther-site and ordered nearest-neighbor local operator pairs, retaining all global PQG. Model has 33375+69170 variables, 1357 equalities, local blocks 74,74,32,32.

## Warm numerical continuation

Numerical global primal taken from same-coupling U8 minimal state, global dual from projected U8 minimal full X. Local primal taken from same-geometry U6 ext12 final state. Local dual is half blend of old U6 ext12 reduced dual (rescaled to preserve original multipliers) and projected U8 minimal full dual matrices zero-padded to ext12 (assert old lists exact prefixes). Numerical ADMM rho=0.008 carried forward from U6, no matched comparison on this coupling. All choices are numerical initializers only: fixed-sector constraints, U8 objective and EOM, exact residual and Gram PSD loss independently rebuilt. 500+500 updates, save complete numerical states before repair. Test eight different repair stopping times and preserve inferior candidates/proposals in logs. At500 best proposal −0.57226436 (stop32); at1000 best −0.5672380824 (stop22), longer repair32/48 worsened. Primal −0.562830 (approximate, NOT lower bound), residuals 3.48e−5 and 8.67e−5.

## Exact result

Raw exact lower/site:

    -168529842037532377198531347077113/297105609428491265975789813760000

Outward safe floor −567239/1000000/site = −0.567239, total −567239/10000. Strict improvement +0.018949/site over current minimal lower −0.586188, closes 31.17% of remaining gap relative to stochastic AFQMC; +0.168854333/site vs earlier pre-PQG lower. Independent exact replay passed first attempt: 162.98 seconds, RSS1123372KiB, exit0. Solve 354.59 seconds, max RSS1976032KiB, exit0. Total approximately 8.6 minutes, one cloud CPU, 3GB virtual-address-space guard, no workstation GPU. No claim upper energy, exact ground state, thermodynamic limit, or official leaderboard acceptance.

## Independent replay and regeneration

    cd lts_hubbard_L10_U8_ext12
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python phase_control.py
    python solve_U8.py 8
    python exact_finite.py 10 8 50 ext12 ext12_U8_1000.npz U8_replay.json

Regeneration uses frozen U8 minimal saved state/witness and U6 ext12 final saved state in sibling prior directories. Saved-witness exact replay requires only the selected witness and exact checker with original source, not the initial optimizer states. Previous preliminary 500-step witness and both complete 500/1000 numerical states remain in this directory. All other artifacts in compact archive, large witnesses separate. No external writes.
