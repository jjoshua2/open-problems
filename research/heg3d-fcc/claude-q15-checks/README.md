# Two-seed checks of the 137 and 178 electron fcc states (part of index item Q-15)

The states and the kernels come from `../claude-q15`. This folder holds the checks.

- `kcheck.py`: our kernels against the verifier's own log|psi| and local energy, for each of the 11 states. Results in `verifier/kcheck.log`. Lines there come from parallel runs and are interleaved, `verifier/kcheck.json` has the largest differences per row.
- `sjb_lu.cpp`: `../claude-q15/sjb.cpp` with a faster determinant. `cmplib.py` shows that both make the same moves.
- `vscore2.py`: the verifier's `evaluate()` with the sampler and local energy in our kernels. `w.sh` runs all rows. **The unmodified verifier was not run.**
- `verifier/`: score cards, logs and `seeds.txt`, with the seed of every run, drawn at random before it started.
- `entries/`: state, weights, instance and the `logpsi-check` output of each row.
- `mkentry2.py`: writes the entry text from the two runs.

**181 electrons (polarized):** all seven rows are qualified in both runs, and rs 50 has three. `verifier/v_181p_50_s1` was run by another session. In `mkentry3.py` and `finish181.py`, which write these texts, that run is `s3`, and `verifier/v_181p_50_s3` is `s1`. The second runs at rs 80 and 100 were stopped by a machine restart and went on from their checkpoints, so `wall_s` in their score cards covers only the part after it. `verifier/x_h181p_60.log` holds extra samples drawn after a kinetic warning at rs 60.
