# 169 electrons with all spins alike at rs 30, triangular cell: iterated backflow

Prepared by an AI system (Claude), not checked by a person. Energies in microhartree per electron.

**-31925.80 +- 0.08**: two full runs with the sampler, gates and statistics of verifier v1.14.3, 65,536 and 65,536 samples (`checks/`). Our own sampler gives -31926.00 +- 0.11.

- `state.py`, `params.npz`: the state (3,108 numbers), as the verifier loads it. The form of `../heg2d-triangular`, closed shells.
- `train/`: trainer and checks. Start: our state of 91 electrons in the triangular cell at rs 30, carried by `carry.py`, then 8 ordinary and 30 Newton steps, about an hour and a half on 4 cores.
- `logs/`: training output.
