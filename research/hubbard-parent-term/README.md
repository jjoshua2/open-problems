# The energy of the state itself as a term of the state, fast enough for cells of 96 to 192 sites

The term is from [`gas-pair-amplitude/theory/lattice/trained/large`](https://github.com/jjoshua2/open-problems/tree/claude/project-thread-lvyxf2/research/gas-pair-amplitude/theory/lattice/trained/large) (thread "Discover formulas that lower record energies"):

    psi(x) = psi0(x) [ c0 + sum_k c_k f_k(x) + ce E0(x) ],     E0(x) = (H psi0)(x) / psi0(x)

psi0 is the paired conditioned-backflow state, f_k the two-body response (`research/hubbard-paired-response`). No part of E0 does the work alone: E0 needs all hops of every
configuration, 412 on 8x12 and 690 on 10x16 with t', each a Pfaffian ratio. That made one amplitude cost 23 ms at 96 sites and 62 ms at 160, and a verifier run days long at 160.

## What makes it fast

1. **One hop from tables** (`package/hop.h`, `hop()` and `cache2()`). A changed column of the outer hopping is its unconditioned part B0 plus a short list. The products B0^T Omega B0 and
   B0^T Omega E are made once per configuration, so a hop reads Omega at about 51 rows instead of all N + 2L (276 and 460). The small Pfaffian matrix is close to the standard J, so its elimination needs no pivoting
   once pairs are put side by side (with a pivoting fallback). 2.4 times faster at 96 sites, 3 at 160.
2. **Configurations one hop from a common one share their work** (`package/ehost.cpp`, `group()`). The verifier's local energy asks for all neighbours of a sample in one call. A configuration two hops away is
   reached through at least two of them and its amplitude is computed once; each neighbour's matrices come from the centre by one update. The centre is found from the rows themselves (majority of
   the next 24), and rows without such a centre are computed one by one. Next to a zero of psi0 (ratio below 0.001) a row is computed from scratch.
3. **Markov chains keep their matrices** (`chains()`), as in the host of `research/hubbard-paired-response`: a proposal one move away gets its amplitude, and the matrices for its own energy, by one update each.
   Recomputed after 40 accepted moves or a move that shrinks the amplitude tenfold. 1.4 to 2 times faster in burn-in.

Core-milliseconds per amplitude, 4 cores:

| | one by one, before | one by one, now | neighbours of a sample, before | now |
|---|---|---|---|---|
| 8x12 | 23.3 | 12.4 | 43 to 45 (*) | 6.7 to 7.5 (*) |
| 10x16 | 62.4 | 34.2 | 119 to 127 (*) | 11.3 to 12.7 (*) |

(*) measured while another job of four threads ran, so about twice the free value; compare within a pair only.

Checks: `hop_test.py` (every hop of 8 configurations against the old ratio: largest difference 4e-14 and 4e-12), `single_test.py` (whole amplitudes against the old host: 7e-15),
`group_test.py` (random neighbours of 6 configurations against the old host: median 1e-14 to 5e-14, largest 2e-9 in log|psi|, all signs equal), `verifier_layout.py` (the verifier's own list of connected configurations
on 8x12: all are recognised as groups), `chain_test.py` (220 steps of 32 chains against the old host: 1e-11 to 3e-10), and `logpsi-check` of the verifier on the 8x12 package (largest difference 1.6e-11).

Estimated verifier run with 16,384 samples on 4 free cores: about 3 hours at 96 sites and 11 at 160. At 160 sites more than half of it is the burn-in, whose configurations are not neighbours.

## What the term gives

Energy of H on the term needs E0 at every neighbour of a sample. `sample.py` takes about 100 of the hops, with known probabilities, and corrects for them (checked: with all hops it equals the exact sum). `sample_exact.py` with `psq.cpp` does the whole sum with the shared work, 4 times cheaper than before
(1.7 core-seconds a sample at 96 sites, 5.7 at 160; `square_test.py`: equal to the old sum in 11 digits) and only about twice the cost of the estimate, which it replaces.

| cell | samples | sums | change beyond the state before, per site, held out by chains |
|---|---:|---|---:|
| 8x12 | 3,072 | estimated | -0.0010(4), beyond a refit of the response |
| 10x16 | 4,736 | estimated | -0.0004(8); the term alone at a coefficient of -0.04: -0.0005(4) |
| 10x16 | 1,408 | exact | **-0.0019(4)**; the term alone at -0.04: -0.0015(3) |

The two 10x16 samples differ by 2 standard errors at the fixed coefficient. The estimate has large errors on single samples there, so the exact sums count, but only direct samples or a verifier run settle it.
The state before is about -0.7435(2) and the listed value -0.7434, so about -0.745 is expected.

## To resume (paused 2026-12-31)

`8x12/` and `10x16/` are complete packages that passed the verifier's `logpsi-check` (2e-11 and 9e-10). Neither has a verifier run. Next: `op_verify.py score` on `10x16/` with 16,384 samples, `--chunk-size 32768 --host-chunk 65536`
and `--max-hours` above the default 8 (estimate 6 to 10 hours on 4 free cores), then on `8x12/` (about 3 hours). Fits: ridge 30 (10x16, `x1610.npz`) and 10 (8x12, `h12.npz`).

## Files

`mk.sh hops` (then `mk.sh hop_test`), `sample.py`, `kinds.py` (gain by kind of hop, held out by chains), `g2h.py` and `pfitw.py` (fit of the state), `emake.py` (package). The Python files import `ppf.py`, `prf.py`, `factor.py`, `fit.py`, `lfit.py`, `hubbf.py`
of `research/hubbard-paired-response` and its parents from `/tmp/w2`; adjust that path. States: `/mnt/project-files/hubbard-coupling/tprime-0.2/parent-term/` of the project.
