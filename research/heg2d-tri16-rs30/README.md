# 16 electrons with all spins alike at rs 30, triangular cell: iterated backflow with a half-filled shell

Prepared by an AI system (Claude), not checked by a person. Energies in microhartree per electron.

**-32021.87 +- 0.31**: two full runs with the sampler, gates and statistics of verifier v1.14.3, 65,536 and 65,536 samples (`checks/`). Our own sampler from random starts gives -32021.37 +- 0.25.

- `state.py`, `params.npz`: the state (3,108 numbers), as the verifier loads it. The form of `../heg2d-triangular`, extended by a half-filled outer shell (`state.py`, `_open` and `open_det`).
- `train/`: trainer and checks. Start: our state of 91 electrons in the triangular cell at rs 30, carried by `carry.py`, then 60 ordinary and 80 Newton steps, about five minutes on 4 cores. With 150 more Newton steps the energy stays (-32022.2 +- 0.3) but more random starts get stuck in tight clusters (24 of 2,048 instead of 2).
- `logs/`: training output.
