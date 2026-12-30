# Two-sampler check of the periodic 16x16 Ising entry (TFIsing/square_256_P_3.05, #286)

The state is the one of `research/tfising-dmrg` on `claude-q19-ising-20261223`; nothing was retrained.

| file | what it is |
|---|---|
| `dstate.cpp` | the state as a C library for the verifier (`--state c:dstate.so --params P16.dst`), double precision, build line at the top |
| `P16.dst`, `todst.py`, `vmcc.py` | the weights in that library's format and the converter from the training file |
| `reference.npz`, `compare.py` | configurations with log psi from the original code, and the comparison (largest difference 1.6e-10) |
| `run.sh` | the pair (research verifier 2.10.0, commit 248067cf); running it again goes on from the save |
| `pair/` | plan, logs, both cards with diagnostics, summary |
| `mix.cpp`, `look.py` | own single-flip sampler on the same library, and the R-hat a run of given length shows even at equilibrium |

Result: both samplers give the entry's energy, the pair does **not** pass, because the second one's R-hat is 1.0627 (limit 1.05).
`look.py` finds 1.062 on average (1.049 to 1.075 in 64 windows) for settled chains of that length (64 samples each), so this state
usually fails that test at that length, however long the warm-up. See `log/2026-12-30-X-ising-21-pairs-Claude.md` on `research-index`.
