# Exact ground states of five small QMBL spin instances

Full exact diagonalisation (no spatial symmetry imposed) with `ed_spin.py`:

| instance | Hamiltonian | space | dim | E total (QMBL convention) | E / site | residual |
|---|---|---|---|---|---|---|
| `TFIsing/square_16_O_1` | -Σ Z Z - h Σ X, h = 1, 4x4 open | full 2^16 | 65,536 | -26.8605046395279 (Pauli) | -1.6787815399704937 | 5.7e-14 |
| `TFIsing/square_16_O_2` | h = 2 | full 2^16 | 65,536 | -35.90725762040889 | -2.2442036012755557 | 1.7e-14 |
| `TFIsing/square_16_O_3` | h = 3 | full 2^16 | 65,536 | -50.18662388277774 | -3.1366639926736086 | 4.6e-14 |
| `TFIsing/square_16_O_3.5` | h = 3.5 | full 2^16 | 65,536 | -57.824369776403735 | -3.6140231110252334 | 1.1e-13 |
| `Heisenberg/chain_16_P` | Σ S·S, 16-site ring | full S^z = 0 | 12,870 | -28.569185442467102 (Pauli) = -7.1422963606167755 (S·S) | -0.44639352253854847 (S·S) | 6.2e-15 |

Sites i = x·Ly + y. Each run takes about a second on one CPU core.

## Why these are the global ground states

The TFIsing runs diagonalise the whole 2^16-dimensional space, so every symmetry sector is included. The
Heisenberg run diagonalises the whole S^z = 0 sector, which contains a component of every SU(2) multiplet, so its
lowest eigenvalue is the global ground-state energy. (For TFIsing h = 1 the two lowest levels are split by only
7.8e-5; the solver resolves both, see `lowest` in the JSON files.)

## Commands

    pip install numpy scipy
    python ed_spin.py tfi  --Lx 4 --Ly 4 --bc O --h 1   --out logs/tfi_square_16_O_1
    python ed_spin.py tfi  --Lx 4 --Ly 4 --bc O --h 2   --out logs/tfi_square_16_O_2
    python ed_spin.py tfi  --Lx 4 --Ly 4 --bc O --h 3   --out logs/tfi_square_16_O_3
    python ed_spin.py tfi  --Lx 4 --Ly 4 --bc O --h 3.5 --out logs/tfi_square_16_O_3.5
    python ed_spin.py heis --Lx 16 --bc P               --out logs/heis_chain_16_P

## Validation

* Same script against QMBL's exact rows: `TFIsing/chain_10_O_1` -12.381489999654772 (QMBL -12.381489999654734),
  `TFIsing/chain_10_P_1` -12.78490644299932 (QMBL -12.784906442999322), `Heisenberg/chain_20_P` -35.61754611950581
  Pauli (QMBL -35.61754611950579), `Heisenberg/chain_20_O` -34.72989333759583 Pauli (QMBL -34.72989333759587).
  Logs: `logs/check_*`.
* The ground-state energies of the QMBL verifier's own operator for the four TFIsing instances
  (verifier v1.11, commit 8462983, built from QMBL's instance files; `check_with_verifier.py`,
  `logs/check_verifier_operator.log`) agree with the table to about 1e-13. The verifier has no chain lattice, so
  the Heisenberg chain is checked by the 20-site rows above.
