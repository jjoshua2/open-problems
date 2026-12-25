# Finite 10×10 doped Hubbard certificate U=4, N↑=N↓=40

Actual QMBL identifier Hubbard/square_100_P_40_4, live source blob ee254d136d4715ecbf8b99d0f8d973320ffa7cbd. Unshifted nearest-neighbor t=1 Hubbard square periodic torus, 100 sites, 200 undirected edges, total N=80 (not Nf=80). No PH symmetry imposed. Inventory of 10×10 actual official rows is in inventory.json; the only doped periodic row is this one, no mixed PA transfer. Strongest prior lower registry checked live at blob 04eedd3e5627c2b447f55800c6fe62051ce9bd9e was −1.338263/site. Listed best variational scored −1.11260534702/site (Ole #107, independently remeasured by QMBL); RC projection −1.1135 is not a strict bound or exact ground state.

Use identical exact L10 cyclotomic phase reconstruction and integer/radical certificate from ../lts_hubbard_ext36_L10. Its independent symbolic and finite adjacency tests passed L4/6/8/10. Exact checker SHA is unchanged. Retain full global PQG and minimal onsite/nearest-neighbor moments. Transferred half-filled U4 primal/dual as numerical initializer only; do not assume previous state is feasible at changed N. New N=80 contraction/number equalities, scalar constants, trace bounds, and PSD residuals rebuilt in this independent replay. Source enumeration and approximate solver credited to detochenko's LeftToSolve #346726, ../lts_hubbard_comp346726/run.py SHA256 81c854a1a2b8366886e8fab9fdfb29741f6e51c2f0d99dc7654ac549b664ee12; source inherited Apache-2.0. Numerical energies not proof.

## Result

Exact raw lower/site −87910475799075968175751225751581/74276402357122816493947453440000. Safe rational floor −1183559/1000000, total −1183559/10000. Strict gain +0.154704/site, 68.6% of old gap to the verified variational value. Selected 800 steps saved U4_800.npz; solver 107.01s, exact checker 32.14s, peak RSS477048KiB, exits zero. All before/after and weaker numerical candidates preserved.

## Regeneration/replay

    cd lts_hubbard_L10_doped
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python solve_doped.py 4
    python exact_finite.py 10 4 40 minimal U4_800.npz U4_replay.json

Regeneration reads previous half-filled U4 numerical state from ../lts_hubbard_L10_couplings/U4_state.npz. Exact saved-state replay requires only the selected witness, checker and original enumeration source, not that initializer. No external submission or new official score.
