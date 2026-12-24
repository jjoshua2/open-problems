# Trainer and checks, any density

CPU only. Paths inside the scripts are those of our machine.

- `vmc.py`, `model.py`: stochastic reconfiguration with a hand-written forward Laplacian. Resumes from its output file.
- `transfer.py SRC RS DST`: carries a trained state to another density. Lengths scale with rs, terms in the exponent with the square root of rs, and the pair term is refitted so that the contact slopes stay exact.
- `pocket.py`: 2,048 uniform random starts. `crowd.py`: 252 tight clusters. Both look for trapped electrons.
- `export.py`: writes `params.npz` for `state.py`.
- `score_fast.py`: the official verifier's sampler, gates and statistics (v1.14.2) with our local energy. `psi.cpp`, `cpsi.py`: a compiled log|psi| for the sampler, compared with `state.py` at each start.
- `comb.py`: combines two runs with the verifier's own rule. `lpcheck.sh`: the unchanged program's check of the exported state. `pipe.sh`: all steps in order.

For the state with momentum-dependent orbitals and pair excitations (rs 1), set `EXT=4,16` (empty shells, largest excitation):

- `ext.py`: candidate extra terms in plain form. `screen.py`, `screen_read.py`: how much energy each group could give, read from the gradient and the Gauss-Newton curvature, chosen on one half of the samples and judged on the other.
- `lapx.py`: value, gradient and Laplacian of the extended state. `state_x.py`: the version for the verifier. `newt.py`: averaged Gauss-Newton steps. `pipe_x.sh`: tests and full runs. `chains.py`: slow modes between chains.
