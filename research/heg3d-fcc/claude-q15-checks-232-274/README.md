# Full checks of the 232 and 274 electron fcc states (Q-15)

Claim: `claims/X-q15-checks-232-274.md` on `research-index`. States: `claude-q15-fcc-20261223`, unchanged.

- `entries/`: state, weights, reference configurations and the verifier's `logpsi-check` output, one folder per row.
- `verifier/`: finished runs (`v_CELL_RS_s1` all-electron moves, `s2` one-electron moves), random seeds with the time they were drawn, crowded starts (`c_h*`), fresh samples (`s_h*`), kernel check (`kcheck.json`).
- `vscore3.py` runs the verifier's `evaluate()` (v1.14.3) with the sampler and local energy in our C++ kernels.
- `sjb_lf2.cpp` is the sampler. Metropolis decisions use single precision determinants, and any decision closer than 0.02 is redone in double precision. `t_lf2.py` compares its chains with the double precision version `sjb_lu.cpp`: identical. `mkf.py` and `mkf2.py` build it from `sjb_lu.cpp`.
- `kcheck2.py` compares log|psi| and the local energy with the verifier's own (reverse-mode Laplacian, because the forward one needs too much memory at this size).
