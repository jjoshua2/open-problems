Helium control state for the research verifier. `python make.py` writes `params.npz` (needs mpmath), then

    run_pair.py --instance-file instances/Atom/He_q0_s0_none.json --state jax:state.py:build --params params.npz --max-hours 3 --dir pair

Seeds of the pair in the log: see `plan.json`.
