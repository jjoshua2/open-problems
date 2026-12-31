# Second-order factor on the pyrochlore and shuriken cells

The factor is the one worked out in `research/weak-magnets` (branch `claude/project-thread-tnoj1t`, commit b2e8b96a), whose `pair.cpp`, `pair.py`, `second.py`, `state.py` and `fast.cpp` are copied here. The pair states are those of this folder; 192, 256 and 432 sites come from `research/spin-phase-map` (branch `claude/project-thread-04tkha`).

`cells.json` holds the six numbers for each cell and the energy per site forecast from reweighted samples. It is committed before any direct sampling with these numbers. Earlier direct runs with other, freely fitted numbers exist for 108, 192, 216 and the old 256-site state, and are not used here.

Build with `sh build.sh`. Then `scan.py` tunes and forecasts, `sample.py` measures, `make_entry.py` writes the files for the official verifier.
