# The tilted square with 288 sites

`Hubbard/square_288_P_120_U` (120+120 electrons, 1/6 holes, U = 6, 4, 2) is the square torus with edge vectors (12, 12) and (-12, 12). It equals a 12x24 torus whose x edge is joined with a shift of 12 along y, so one line in `hubbf.site` and the shortest images (`hubbf.near`) are all the engine needs. The C++ code works on neighbour tables and is unchanged.
In these files 12 x 24 always means this cell. A stripe with period 6 fits.

Put these files over `research/hubbard-backflow` (branch `claude/project-thread-oztfqa`, 40f2c0f2) and `research/hubbard-paired-response` (branch `claude/project-thread-zi246i`, 158e5cc2), with `fit.py` and `lfit.py` of `research/hubbard-response` (0bc001e9). `bash build.sh hubbf pbf tbf cbf ppf prf`.

    python3 test_tilt.py                                       # neighbours, wave vectors and symmetries against the point set
    python3 starts.py tables.npz out.npz stripe 128 8          # start from 12x12 tables; plain: no stripes; d:0.02:0.1: weak d-wave pairs
    python3 withresp.py out.npz response_12x12.npz w.npz       # attach response coefficients of 12x12
    python3 pfeat.py w.npz f.npz 40 128 60 22                  # features on 5,120 samples of the start
    python3 scale.py w.npz f.npz response_12x12.npz q.npz      # one number for the carried coefficients
    python3 make.py q.npz package 288 1                        # verifier files, sites in the order of the verifier's tilted square

`verifier-tilted-hubbard.patch` lets verifier v1.14.3 (83528b6) build the cell, which it refuses although QMBL lists it as supported; `verifier-issue.md` is the text for the maintainers, filed on 2026-12-24 as [verifier issue 9](https://github.com/quantum-many-body-leaderboard/verifier/issues/9).

`entry/` holds the verifier files of the three states: `host_state.py` with `host.cpp`, `prf.cpp` and `cbf.cpp`, and per cell `instance.json`, `state.npz`, `configs.npz` (for `logpsi-check`). They run with the patched verifier:

    git apply verifier-tilted-hubbard.patch      # in a clone of the verifier at 83528b6
    python op_verify.py score --instance-file instance.json --state python:host_state.py:build --params state.npz --seed 1 --min-samples 8192 --chunk-size 32768 --host-chunk 65536
