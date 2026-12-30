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

`entry/` holds the verifier files of the three states without stripes, and of the striped state at U = 6 (`_6_stripes`, higher by about 0.0004, measured with our own code only): `host_state.py` with `host.cpp`, `prf.cpp` and `cbf.cpp`, and per cell `instance.json`, `state.npz`, `configs.npz` (for `logpsi-check`). They run with the patched verifier:

    git apply verifier-tilted-hubbard.patch      # in a clone of the verifier at 83528b6
    python op_verify.py score --instance-file instance.json --state python:host_state.py:build --params state.npz --seed 1 --min-samples 8192 --chunk-size 32768 --host-chunk 65536

## Order at 1/6 holes

12x12 with 60+60 electrons, both states trained on the same cell, with the two-body response; energies per site. The state without stripes has weak d-wave pairs (field `d:0.02:0.1`) and no moments.

| U | without stripes | stripes, period 6 | difference |
|---|---|---|---|
| 2 | -1.29670(5) | -1.29573(6) | -0.0010(1) |
| 4 | -1.0777(1) | -1.0763(1) | -0.0014(1) |
| 6, first response fit | -0.92942(17) | -0.9286(2) | -0.0008(3) |
| 6, second fit, official verifier | -0.929887(74) | -0.929155(63) | -0.0007(1) |
| 10, first response fit | -0.76500(15) | -0.76465(16) | -0.0003(2) |
| 10, second fit | -0.76582(17), own sampling | -0.765174(79), official verifier | -0.0006(2) |
| 15, first response fit | -0.66992(26) | -0.66879(25) | -0.0011(4) |
| 15, best state | -0.66972(17), own sampling | -0.66863(12), official verifier, energy factor | -0.0011(2) |

U = 2, 4 and the stripe at U = 6 are from `research/hubbard-paired-response` (branch `claude/project-thread-zi246i`). At U = 10 the second fit used 10,240 samples without stripes and 5,120 with them. On the 288 sites at U = 6: -0.928890(100) without stripes (verifier with the patch), -0.92859(12) sampled with them.

No stripes is the lower state of our family at every U tried, 2 to 15. Without the response the stripe leads from U = 6 on (-0.9260(2) against -0.9255(2) at U = 6, -0.76243(16) against -0.7611(2) at U = 10): the response lowers the state without stripes by 0.0037 and 0.0043, the stripe by 0.0026 and 0.0022.

At 1/8 holes (63+63 electrons, U = 8) the stripe with weak pairs stays lower by 0.0007(3) at the same stage: -0.7578(2) against -0.75708(22) (F18 in `../hubbard-backflow/FORECASTS.md`).

## Energies on the 288 sites

Verifier v1.14.3 with the patch, 8,192 samples, seed 1, qualified:

| U | energy per site | listed (Roth et al. 2025) |
|---|---|---|
| 6 | -0.928890(100) | -0.91859(6) |
| 4 | -1.077835(70) | -1.07256(5) |
| 2 | -1.297741(29) | -1.29563(3) |
