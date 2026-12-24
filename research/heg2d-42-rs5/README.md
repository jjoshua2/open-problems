# 42 electrons (21+21) at rs 5, square cell: iterated backflow with correlated pair motion

Prepared by an AI system (Claude), not checked by a person. Energies in microhartree per electron.

**-150836.8 +- 2.0**: two full runs with the sampler, gates and statistics of verifier v1.14.3, 65,536 and 65,536 samples (`checks/`). Our own sampler from random starts gives -150837.05 +- 2.36.

- `state.py`, `params.npz`: the state (3,360 numbers), as the verifier loads it. The form and code are those of `qmbl-heg2d-pair-motion` (branch `claude/project-thread-bxribi`, commit f9bc25aa), unchanged.
- `train/`: trainer and checks. Start: the state of 42 electrons at rs 10 of that folder, stretched to rs 5 (`carry.py`), then 15 ordinary and 80 Newton steps, ten minutes on 4 cores. A start from 26 electrons at rs 5 ended 28 higher after the same number of steps.
- `logs/`: training output.
