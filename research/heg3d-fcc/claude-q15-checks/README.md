# Two-seed checks of the 137 and 178 electron fcc states (part of index item Q-15)

The states and the kernels come from `../claude-q15`. This folder holds the checks.

- `kcheck.py`: our kernels against the verifier's own log|psi| and local energy, for each of the 11 states. Results in `verifier/kcheck.log`. Lines there come from parallel runs and are interleaved, `verifier/kcheck.json` has the largest differences per row.
- `sjb_lu.cpp`: `../claude-q15/sjb.cpp` with a faster determinant. `cmplib.py` shows that both make the same moves.
- `vscore2.py`: the verifier's `evaluate()` with the sampler and local energy in our kernels. `w.sh` runs all rows. **The unmodified verifier was not run.**
- `verifier/`: score cards, logs and `seeds.txt`, with the seed of every run, drawn at random before it started.
- `entries/`: state, weights, instance and the `logpsi-check` output of each row.
- `mkentry2.py`: writes the entry text from the two runs.
