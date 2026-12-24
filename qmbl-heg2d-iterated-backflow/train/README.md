# Trainer and checks, any density

CPU only. Paths inside the scripts are those of our machine.

- `vmc.py`, `model.py`: stochastic reconfiguration with a hand-written forward Laplacian. Resumes from its output file.
- `transfer.py SRC RS DST`: carries a trained state to another density. Lengths scale with rs, terms in the exponent with the square root of rs, and the pair term is refitted so that the contact slopes stay exact.
- `pocket.py`: 2,048 uniform random starts. `crowd.py`: 252 tight clusters. Both look for trapped electrons.
- `export.py`: writes `params.npz` for `state.py`.
- `score_fast.py`: the official verifier's sampler, gates and statistics (v1.14.2) with our local energy. `psi.cpp`, `cpsi.py`: a compiled log|psi| for the sampler, compared with `state.py` at each start.
- `comb.py`: combines two runs with the verifier's own rule. `lpcheck.sh`: the unchanged program's check of the exported state. `pipe.sh`: all steps in order.
