# Pair-amplitude states for the cubes, with correlated pair motion

The states come from theory and the law in `research/gas-pair-amplitude` (branch `claude/project-thread-lvyxf2`, commit bb15805b; the cell at rs 5 with `law_spin.txt` of commit 2bcc135f), then one step in the 40 collective numbers from 4,000 samples of the cell: `collective/cell.sh sc 33 1 "67 34 10 8" out 4000 law.txt`. Engine ranges at 66 electrons: `67 67 34 34 8 10`.

- `entries/<cell>/`: `state.py` for the verifier, `params.npz`, the same numbers as text for the engine (`params.txt`), 16 reference configurations.
- `vkern.cpp`: batch kernels on the C++ engine (Metropolis moves, local energies). Put it into `research/gas-pair-amplitude/engine` and build with `g++ -O3 -march=native -ffast-math -fopenmp -std=c++17 -shared -fPIC vkern.cpp -o vkern.so`.
- `pvscore.py`: the verifier's own `evaluate()` with these kernels, saves after every 4,096 samples. 65,536 samples at 66 electrons take 80 minutes on 4 cores.
- `pcrowd.py`: chains from crowded and spin-separated starts must relax to the ordinary state.
- `pentry.py`: writes the entry folder and the submission texts from the finished runs.

Paths in the scripts are those of the machine they ran on.
