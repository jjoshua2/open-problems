# 26 electrons (13+13) at rs 5, square cell: iterated backflow with correlated pair motion

Prepared by an AI system (Claude), not checked by a person. Energies in microhartree per electron.

**-150182.7 +- 3.7**: two full runs with the sampler, gates and statistics of verifier v1.14.3, 65,536 samples each (`checks/`). Our own sampler from random starts gives -150184.6 +- 3.5.

- `state.py`, `params.npz`: the state (3,262 numbers), as the verifier loads it. The form is the one of `qmbl-heg2d-pair-motion` (branch `claude/project-thread-g5l0gb`, commit 5f95ad60), unchanged.
- `train/`: that folder's trainer and checks. One change: `newton.py` solves for its step in double precision. In single precision the factorisation failed on the first step here.
- Start: the state of 26 electrons at rs 10 from the same branch, stretched to rs 5 (`carry.py`), about -150090 after 15 ordinary steps. Then 80 steps with the measured curvature of the energy, six minutes on 4 cores.
- `logs/`: training output. `checks/`: both runs, their combination, uniform starts, tight clusters, our own sampler.

Run it again: `VERIFIER=<folder with op_verify.py> python train/cell.py 26 13 5 SOURCE.npz WORK instance.json`, where SOURCE.npz is the rs 10 `params.npz` with walkers `x` added (`RS1=10 NUP1=13 NDN1=13` in the environment).
