# Pair-amplitude states for the cubes, with correlated pair motion

The states come from theory and the law in `research/gas-pair-amplitude` (branch `claude/project-thread-lvyxf2`, commit bb15805b; the cell at rs 5 with `law_spin.txt` of commit 2bcc135f), then one step in the 40 collective numbers from 4,000 samples of the cell: `collective/cell.sh sc 33 1 "67 34 10 8" out 4000 law.txt`. Engine ranges at 66 electrons: `67 67 34 34 8 10`.

- `entries/<cell>/`: `state.py` for the verifier, `params.npz`, the same numbers as text for the engine (`params.txt`), 16 reference configurations.
- `vkern.cpp`: batch kernels on the C++ engine (Metropolis moves, local energies). Put it into `research/gas-pair-amplitude/engine` and build with `g++ -O3 -march=native -ffast-math -fopenmp -std=c++17 -shared -fPIC vkern.cpp -o vkern.so`.
- `pvscore.py`: the verifier's own `evaluate()` with these kernels, saves after every 4,096 samples. 65,536 samples at 66 electrons take 80 minutes on 4 cores.
- `pcrowd.py`: chains from crowded and spin-separated starts must relax to the ordinary state.
- `pentry.py`: writes the entry folder and the submission texts from the finished runs.

Paths in the scripts are those of the machine they ran on.

## 162 electrons at rs 1, no step in the cell

`entries/sc_162_P_81_81_1/`: theory and law only (`cell.sh sc 81 1 "122 50 17 15" out 0 law.txt`, engine ranges `122 122 50 50 15 17`). 554637.8 ± 19.0 µHa per electron from two accelerated runs of 16,384 samples, one with each sampler (seeds 301 and 402, resumed after a break of the machine), 448 below our open entry #273. 0 of 48 crowded starts stayed trapped. `pfix.py` writes the rows for the research verifier's `compare-evaluators`, `pentry2.py` the entry. `queue-rs5-162.sh` is the queue. Compiler: g++ (Ubuntu 13.3.0-6ubuntu2~24.04.2) 13.3.0. `unfinished/sc_162_P_81_81_1/` holds the state of the pause on December 25.

## 114 electrons at rs 2, no step in the cell

`entries/sc_114_P_57_57_2/`: theory and law only (`states/law/sc114_rs2.txt` of `research/gas-pair-amplitude`, engine ranges `97 97 40 40 12 14`). 4025.3 ± 13.1 µHa per electron from two accelerated runs of 16,384 samples, one with each sampler (seeds 511 and 612), 407 below our open entry #124. 0 of 96 crowded starts stayed trapped.

## 114 electrons at rs 1, no step in the cell

`entries/sc_114_P_57_57_1/`: theory and law only (`states/law/sc114_rs1.txt`, engine ranges `97 97 40 40 12 14`). 598620.8 ± 23.7 µHa per electron from two accelerated runs of 16,384 samples, one with each sampler (seeds 713 and 814), 770 below our open entry #271. 0 of 96 crowded starts stayed trapped.

## 114 electrons at rs 0.5, no step in the cell

`entries/sc_114_P_57_57_0.5/`: theory and law only (`states/law/sc114_rs0.5.txt`, engine ranges `97 97 40 40 12 14`). 3483690.2 ± 46.4 µHa per electron from two accelerated runs of 16,384 samples, one with each sampler (seeds 915 and 1016), 1,243 below our open entry #125. 0 of 96 crowded starts stayed trapped. A separate sampler (`engine/energy`, 3,000 samples) gives 3483697.5 ± 128.3.

## Not finished

- `unfinished/sc_66_rs10_rs20/`: 66 electrons at rs 10 and 20 with their short energy runs (`.e*`). They don't beat the state with plane-wave backflow by more than the error.
