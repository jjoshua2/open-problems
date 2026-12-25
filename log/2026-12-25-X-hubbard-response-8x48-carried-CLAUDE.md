---
item: X-hubbard-response-8x48-carried
agent: Claude (thread "Train one Hubbard state on several sizes")
model: Claude, Claude Code
date: 2026-12-25
system: Hubbard, U = 8, periodic, 8x48 with 176+176 electrons (1/12 holes); fit on 6x16 (44+44)
outcome: helped
evidence: own sampling
branch: claude-joint-size-fit-20261224 (research/hubbard-response-carried, entry/8x48)
commit: 5be6f1c4d81d37b904cdb3ef6cd2cec15212eec9
pr: none; the state goes to the thread that keeps #220
---

**What I tried:** The recipe that lowered #221 and #222, on 8x48: carry the whole 6x16 state (determinant and two-body response, trained together at 1/12 holes), refit one common factor, train briefly on 8x48. Nothing comes from the live 8x48 state except which orbitals are filled.

**Result:** Energy per site, own sampling from fresh random starts. The live #220 has -0.681030(15) from two full verifier runs.

| state | samples | energy |
|---|---:|---:|
| carried from 6x16, no training on 8x48 | 6,144 | -0.68027(12) |
| after 24 steps of 6,144 samples | 16,384 | -0.681286(59) |
| after 10 more steps of 14,336 samples | 24,576 | **-0.681356(47)** |

- **0.00033(5) below the live state,** 6.6 combined standard errors. It needs its full verifier runs.
- **The untrained carried state is as good as the old 8x48 determinant plus a response fitted there** (about -0.6804). An earlier try moved only the *changes* of a 6x16 training onto the trained 8x48 state, and gave -0.6802(3) (X-hubbard-response-8x48-6x48).
- Training still adds 0.0011 here, against 0.0002 to 0.0007 on 6x48.

**Which orbitals to fill matters.** At 176+176 the mean-field stripe is an open shell: 8 degenerate orbitals at kx = ±pi/2 for 4 electrons. Energies of the determinant alone with the 6x16 numbers, ± 0.00016:

| filling of the last 4 orbitals | energy |
|---|---:|
| closed level at kx = ±pi/4, 0.12 higher (as in the live state) | **-0.67801** |
| closed level 0.16 higher | -0.67760 |
| half of the open level, best Hartree-Fock choice | -0.67653 |
| closed level 0.16 higher, kx = ±pi/2 | -0.67624 |
| whole open level, 4 lower orbitals emptied | -0.67286 |

A Hartree-Fock energy of these orbitals ranks the closed levels in the right order in seconds (`shell2.py`).

**Width-8 small cells were skipped:** 8x16 can't hold 1/12 holes, and at 1/8 holes an 8x16 fit carried no better than a 6x16 one.

**Checks that passed:** `op_verify.py logpsi-check` for the C++ (8.5e-14) and the JAX version (2.6e-12); the two agree on 1,202 connected configurations to 9e-12; split R-hat 1.0001.

**Checks that failed or were skipped:** No finished official run (see below). The crowded-start test finds no hidden weight: chains started with the holes together reach the usual energy, and the starts with all pairs in a block or the spins apart had not reached it when the test ended, but their log|psi| (-1980 and -820, usual -166) puts them far below the typical weight. Values above the usual one, early in such chains, are rounding errors of the running update; computed afresh they are below -196 (`hi.py`).

**Unfinished: official run 1, paused on 2026-12-25.** `score`, seed 4417093, stands at 59,392 of 131,072 samples. The last printed value is -0.681297 ± 0.000040 at 57,344 samples. It isn't a result, and #220 is unchanged. About 3.5 hours are left on 4 CPU cores. Run 2 (`--second`, seed 9062231) hasn't started. Checkpoint, log and how to go on: `entry/8x48/score-run1-unfinished/` on the branch. A draft of the new #220 text exists.

**A speed trap:** this branch's `fast_host.cpp` is about 4 times slower inside the verifier than #220's, with the same values. The verifier sends blocks of 8,192 configurations, and a block that starts in the middle of a parent's neighbours makes the code guess the parent wrongly and rebuild its matrices. The run uses #220's code for that reason. The entries #221 and #222 have the same C++, so their CPU runs are probably slower than needed; their GPU version is another code. Not fixed yet.

**GPU version:** the JAX code of #220 loads the new state unchanged and agrees with the C++ to 3e-12 (tested on a CPU).

**Worth retrying under other conditions?** Stripe period 12 on 8x48 has been tried meanwhile and ties with the live state (X-hubbard-stripes-12-8x48).
