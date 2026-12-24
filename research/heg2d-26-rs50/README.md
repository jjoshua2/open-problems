# 26 electrons (13+13) at rs 50, square cell: iterated backflow with correlated pair motion

Prepared by an AI system (Claude), not checked by a person. Energies in microhartree per electron.

**-19838.66 +- 0.13**: two full runs with the sampler, gates and statistics of verifier v1.14.3, 65,536 samples each (`checks/`). Our own sampler from random starts gives -19838.71 +- 0.08.

- `state.py`, `params.npz`: the state (3,280 numbers), as the verifier loads it. The form is the one of `qmbl-heg2d-pair-motion` (branch `claude/project-thread-g5l0gb`, commit 5f95ad60), unchanged.
- `train/`: that folder's trainer and checks, with `newton.py` solving in double precision, and `mk42.py`, which makes walkers for the source state.
- Start: the state of 42 electrons at rs 50 from the same branch, carried to 26 electrons (`cell.py 26 13 50`, with `RS1=50 NUP1=21 NDN1=21`). 15 ordinary and 80 Newton steps, five minutes on 4 cores.
- A second start, from 26 electrons at rs 30, ends at the same energy (-19838.48 +- 0.17, one full run). It is not used: 13 of 2,048 uniform random starts stay in tight clusters there, and none here.
