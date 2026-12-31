# What trained Hubbard states lack, measured without noise

4x4 sites, 5+5 electrons, U = 2, 4, 8 (t = 1). The state family is the one of our large cells: a conditioned backflow determinant with a pair factor (`cbf.cpp`, `research/hubbard-backflow`, commit 4edbd3b0) times the
two-body response (`prf.cpp`, `research/hubbard-paired-response`, commit 158e5cc2). It is trained here on independent draws from the full enumeration, and every energy is a full sum. The exact state is only used to say how much is missing.

| share of what parent and response still miss | U = 2 | U = 4 | U = 8 |
|---|---:|---:|---:|
| parent misses, t (whole cell) | 0.00269 | 0.00781 | 0.01776 |
| parent and response miss | 0.00083 | 0.00231 | 0.00621 |
| three-electron formula added, or as a backflow | 0.3 to 0.4% | 0.3% | 0.1 to 0.5% |
| three-electron part of the state replaced by the formula | 5.7% | 3.4% | 1.8% |
| H on the full state (one Lanczos step) | 85% | 82% | 80% |
| the same with the hops split by their surroundings, 29 numbers | 86% | 83% | 81% |
| **H on the bare parent, fitted together with the response** | **87%** | **86%** | **77%** |
| H and H^2 on the parent, with the response | 97% | 97% | 93% |

- The formula for three electrons (README one level up) closes 72, 61, 29% when it is put on a pair state without backflow. The trained parent already has this motion.
- What is left after the response is a Lanczos step. The expensive form needs the local energy of the full state for each amplitude. The cheap form `psi = psi0 (c0 + c.f + ce E0)`, `E0 = H psi0 / psi0`, needs one local energy of the
  bare parent, and it is linear like the response, so one linear fit gives all numbers.
- It has to be added, not multiplied: the parent's local energy as a bounded factor on the full state closes 10% at most (`cheap.py`).
- Parameters of the parent hold 1.4% of the variance of the full state at U = 8 (`joint_force.py`), so training parent and response together would not help.

A step with H on a trial state is textbook (Lanczos step). We did not find the form beside a two-electron response in the literature (two searches).

    train_exact.py U 60; response_exact.py U; lacks.py U; refit.py U; cheap.py U        # after ../ed.py U; paths at the top of the files

## Large cells

`large/`: `pfeath.py` samples a response state with the new term as a feature, `pfith.py` fits, `pdirect.py` samples the new state, `emake.py` writes the verifier package (`ehost.cpp`, `host_state.py`).

Gain of the new term per site, on samples that the fit did not see (`pfitw.py`: ridge on the response numbers only):

| cell | gain | own direct samples | our open entry |
|---|---:|---:|---:|
| 8x8, 28+28, U = 8 | 0.00108(22) | -0.757177(249) | -0.755992(82) |
| 8x8, 28+28, U = 4 | 0.00016(10) | | |
| 8x8, 25+25, U = 8 | 0.00038(15) | | |
| 8x8, 25+25, U = 4 | 0.0002(2) | | |

Verifier (research copy 248067cf), 28+28 at U = 8, two runs of 24,576 samples: -0.756732(360), stopped by the time limit and not qualified, and -0.756891(137), qualified. Mean -0.756812(192), 0.0008 below #419.

So it is a term for strong coupling. Cost: 6 to 7.5 ms per amplitude at 64 sites, about 27 ms expected at 144, because `E0` is computed anew for each amplitude.

## No cheaper part of the term will do

`subset.py` (after `response_exact.py`): the same exact cell at U = 8, only some of the hops in `H psi0`, refitted together with the response. Share of what the response leaves:

| hops | closes |
|---|---:|
| all | 76.5% |
| between sites without a second electron | 19.6% |
| that make or break a doubly occupied site, both ways together | 6.3% |
| along x only | 0.4% |
| onto one sublattice only | 0.3% |
| touching one row, or inside half the cell | 0.1% |

The hops only work together: the full sum is small where the state is good, and any part of it is not. So a faster term has to come from a faster way to get the whole sum.
