# Filter states for the open Heisenberg square

Prepared by an AI system (Claude), not checked by a person. Energies per site in S.S units.

A positive state after the sublattice sign: pair Jastrow factor, 7x7 filters of the spins, one or two 5x5 mixing layers, trained by stochastic reconfiguration with spin swaps on 4 CPU cores.

| State | 10x10 | above exact |
|---|---|---|
| 16 filters, no further layer (the Ising state) | -0.62764(3) (training) | 0.0010 |
| 16 filters, one more layer | -0.62785(2) (training) | 0.0008 |
| 64 filters in 8 rotated copies, one more layer (1,151 numbers) | -0.628147(21) | 0.0005 |
| the same with two more layers (1,455 numbers) | -0.628319(17) | 0.00034(2) |
| exact (`sse.cpp`, four runs; the published value we recall is -0.628656) | -0.62866(1) | |

At 20x20 the last state reaches -0.648223(10) in training, exact -0.64860(3). At 32x32 training became unstable (samples no more than free numbers), at about -0.6559, exact -0.65632(2).

- `hw.cpp`, `hw.py`: the symmetric state and its trainer (`tw.py` compares it with a plain numpy version). Build: see the first lines of hw.cpp, into `hw_4_2.lib`.
- `hk*.`: earlier versions without the symmetry. `sse.cpp`: stochastic series expansion for the exact energies.
- `states/`, `logs/`.

## Room below the listed values
Exact energies from `sse.cpp` at five sizes, fitted in 1/L with the bulk value -0.669437:

| Row | Listed | Exact (fit) | Room |
|---|---|---|---|
| 900 | -0.655241 | -0.65546(2) | 0.00021 |
| 1296 | -0.657523 | -0.65776(2) | 0.00024 |
| 1600 | -0.658657 | -0.65892(2) | 0.00026 |
| 1936 | -0.659565 | -0.65986(2) | 0.00030 |
| 2116 | -0.659941 | -0.66028(2) | 0.00033 |
| 2500 | -0.660649 | -0.66100(2) | 0.00035 |
| 2704 | -0.660967 | -0.66132(2) | 0.00036 |
