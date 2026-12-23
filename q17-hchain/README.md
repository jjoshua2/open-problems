# Q-17 stretched hydrogen chains (research only, no PR)

Own NumPy implementation. State: alternating-spin determinants of free-atom
1s orbitals exp(-|r-R_a|) (up on even sites, down on odd), antisymmetry
included; optional pair factor exp(sum_{i<j} a exp(-r_ij/L)).
Direct Metropolis sampling of |Psi|^2, 1024 walkers, burn 1000 + 8000
production single-electron sweeps, record every 4 (2,048,000 configs/cell),
walker-group (32) SEs. Energies Ha/atom incl. nuclear repulsion.
Exact check: N=1 local energy = -0.5 identically.

Repeat: `OPENBLAS_NUM_THREADS=1 python3 run_all.py` then the pair scan /
direct pair runs recorded in results_pair.json (a=-0.8, L=1.5).

| N | R | E/atom (free 1s det) | SE | listed | margin |
|---|---|---:|---:|---:|---:|
| 10 | 10 | -0.50000023 | 0.00000277 | -0.499980 | 0.0000202 |
| 10 | 15 | -0.50000088 | 0.00000066 | -0.499989 | 0.0000119 |
| 8 | 10 | -0.49999873 | 0.00000225 | -0.499985 | 0.0000137 |
| 8 | 15 | -0.49999979 | 0.00000062 | -0.499993 | 0.0000068 |
| 6 | 10 | -0.49999858 | 0.00000255 | -0.499991 | 0.0000076 |
| 6 | 15 | -0.50000102 | 0.00000082 | -0.499990 | 0.0000110 |
| 4 | 10 | -0.49999897 | 0.00000270 | -0.4999977 | 0.0000013 |
| 4 | 15 | -0.50000006 | 0.00000070 | -0.4999991 | 0.0000010 |

Pair factor a=-0.8, L=1.5 (chosen by reweighting stored 4/10 configs,
ESS~1; zeta!=1 rejected: local-energy std x4):
4/10: -0.50000141 +- 0.00000231 (margin 0.0000037, std 0.00125->0.00095);
4/15: -0.50000058 +- 0.00000064 (margin 0.0000015).
This is the simple free-atom limit, not a discovery. No verifier run;
entry packaging is for Grok/M. Library: formulas/stretched-hydrogen-free-atom-determinant.
