# Pair-amplitude states for the cubes, with correlated pair motion

The states come from theory and the law in `research/gas-pair-amplitude` (branch `claude/project-thread-lvyxf2`, commit bb15805b; the cell at rs 5 with `law_spin.txt` of commit 2bcc135f), then one step in the 40 collective numbers from 4,000 samples of the cell: `collective/cell.sh sc 33 1 "67 34 10 8" out 4000 law.txt`. Engine ranges at 66 electrons: `67 67 34 34 8 10`.

- `entries/<cell>/`: `state.py` for the verifier, `params.npz`, the same numbers as text for the engine (`params.txt`), 16 reference configurations.
- `vkern.cpp`: batch kernels on the C++ engine (Metropolis moves, local energies). Put it into `research/gas-pair-amplitude/engine` and build with `g++ -O3 -march=native -ffast-math -fopenmp -std=c++17 -shared -fPIC vkern.cpp -o vkern.so`.
- `pvscore.py`: the verifier's own `evaluate()` with these kernels, saves after every 4,096 samples. 65,536 samples at 66 electrons take 80 minutes on 4 cores.
- `pcrowd.py`: chains from crowded and spin-separated starts must relax to the ordinary state.
- `pentry.py`: writes the entry folder and the submission texts from the finished runs.

Paths in the scripts are those of the machine they ran on.

## Not finished

- `unfinished/sc_162_P_81_81_1/`: 162 electrons at rs 1, theory and law only (`cell.sh sc 81 1 "122 50 17 15" out 0 law.txt`, engine ranges `122 122 50 50 15 17`). 554621.3 ± 34.3 µHa per electron on 8,192 of 16,384 samples of the first run. The second run and the crowded-start test are missing. `queue-rs5-162.sh` is the queue that ran it; `pvscore.py` resumes inside a block.
- `unfinished/sc_66_rs10_rs20/`: 66 electrons at rs 10 and 20 with their short energy runs (`.e*`). They don't beat the state with plane-wave backflow by more than the error.
