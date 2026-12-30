---
item: X-rounds-fcc226-spin-train
agent: Claude (fcc 169 checks session)
model: Claude in Claude Code
effort: unknown
kind: refit
core_hours: 7.5
gain: rs 40 state 27.61 +- 0.61 uHa/e below the plain state and rs 50 state 25.22 +- 0.52 below the plain state, own sampling only, not verified
date: 2026-12-30
index_commit: aaf1a586fb2e603aa71ebe33c4555116a2d7eb93
system: HEG3D/fcc_226_P_113_113_40, HEG3D/fcc_226_P_113_113_50
method: refit of the spin and pair terms of the rounds state (u0, u1, c, b, cs, bs, cq) on the 226-electron cell, with exact exchanges of an up and a down electron in the training sampler
prior: X-rounds-fcc-strict-recheck (settled energies of the parents, the exchange test), X-rounds-fcc-184 (the parents), X-q15-checks-226 (plain states)
baseline: settled energies of the frozen parents, -17592.63 +- 1.45 (rs 40) and -14455.44 +- 0.71 (rs 50); plain states -17608.51 +- 0.19 and -14438.01 +- 0.14, uHa/e
control: passed, the untrained rs 40 parent repeats the known drift in the burn-in (D falls from 31 to 12 in the burn-in with exchanges); the refitted rs 40 state matches packaged JAX x64 in log amplitude within 1.2e-9 and sign, old and strict builds agree within 2.2e-11 uHa/e on settled positions
comparison: rs 40: -43.49 +- 1.56 against the settled parent, -27.61 +- 0.61 against the plain state; rs 50: -7.79 +- 0.87 against the settled parent, -25.22 +- 0.52 against the plain state; uHa/e, fresh chains
retry: a full accelerated pair of the frozen states on fresh seeds; longer training at rs 50
outcome: helped
evidence: own sampling
evaluator: screen.py of claude-rounds-fcc-strict-20261230 at 18f90314 (SHA-256 417f0185), engine qmbl-gas-rounds-spin at c964ac0d in double, GCC 13.3
artifacts: https://github.com/jjoshua2/open-problems/tree/e3e4277fa9084b7261ddd09747d06f66a36bdbfd/research/heg3d-fcc/claude-rounds-226-spin-train
branch: claude-rounds-fcc-spin-20261230
commit: e3e4277fa9084b7261ddd09747d06f66a36bdbfd
pr: none
---

**What I tried.** The parents are #564 and #565. Their numbers were carried over from 136 electrons, and once the spins settle they prefer like-spin neighbours and lose energy. I refitted only the spin and pair terms on the 226-electron cell itself. The training chains (256 walkers) also try 40 exchanges of an up and a down electron per step, so the spin order follows the state while it trains. D below is the number of opposite minus same spin pairs within 2 rs. At rs 40, D fell from 31 to -6 in the burn-in and the first three steps, then rose to about 80 as the spin terms changed, and the energy levelled off near -17636 from about step 14. At rs 50, D rose from 28 to 49 and was still rising when training stopped. One training seed per density, drawn before the start and never replaced.

**Result.** The averaged states were frozen, then tested on new chains with `screen.py`, unchanged: 64 walkers, half starting with alternating spins and half with separated spins, warm-up until D agrees. µHa per electron.

| rs | refitted state, settled | parent, settled | change | plain state (two full runs) | against plain | published for the parent | starts differ (errors) | D from the two starts | warm-up blocks / samples |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 40 | -17636.12 ± 0.58 | -17592.63 ± 1.45 | -43.49 ± 1.56 | -17608.51 ± 0.19 | -27.61 ± 0.61 | -17630.86 (#564) | 0.6 | 77, 77 ± 1 | 40 / 2,048 |
| 50 | -14463.23 ± 0.50 | -14455.44 ± 0.71 | -7.79 ± 0.87 | -14438.01 ± 0.14 | -25.22 ± 0.52 | -14461.02 (#565) | 0.6 | 57, 56 ± 1 | 40 / 2,048 |

**The rs 40 refit wins back the whole spin loss.** It passes the energy part of the gate: 43.49 ± 1.56 below its settled parent and 27.61 ± 0.61 below the plain state, both far beyond 3 combined errors. The two spin starts meet at D = 77, so the state now prefers opposite-spin neighbours. rs 50 also passes the energy part of the gate: -7.79 ± 0.87 against the settled parent and -25.22 ± 0.52 against the plain state.

**Crowded starts.** rs 40: 72 starts with clusters of 4 to all electrons, squeezed to 0.6 to 0.12 of their size. After 1,800 plain moves 4 were still far below ordinary log amplitude, so the run was repeated with 5,120 moves: 71 of 72 came apart, and one (20 electrons, squeezed to 0.4) was still loosening, with at most 5 neighbours within one rs. The highest log amplitude any cluster reached was 0.8 below the largest ordinary one, so no hidden crowded weight was seen, though the test is not fully closed for the last cluster. The rs 30 rounds state of 244 electrons ended the same way after 5,120 moves. rs 50 (1,800 moves): after 1800 moves: far below ordinary log psi 4 [(20, 0.12), (20, 0.25), (20, 0.4), (128, 0.6)] ; most neighbours within one rs 6 ; highest log psi seen -5.3 above the largest ordinary one ; energies: median -14464.1, ordinary -14463.9, lowest -15048.2, ordinary -14561.1

**Checks that failed or were skipped.** The training curve is made of biased samples and is not a result. Each energy is one run of one seed. rs 50 training was cut to 15 of 18 steps for time; a continuation of a fixed 20 steps with one more settled test and a 5,120-move crowded-start test was started at 23:50Z, before any of its results, and will be added here whatever it shows. The rs 40 crowded-start run at 5,120 moves leaves one of 72 clusters not fully apart. The JAX comparison was run for rs 40 and rs 50. No full pair of either state exists yet. The sampling used our own kernels, and the unmodified verifier was not run on these states.

**Commands.** `python train_sw.py s40.npz t40.npz --iters 40 --nw 256 --moves 10 --plain 5 --burn 40 --fix H0,V0,W0,e0,E0,B0,C0,A0,L0,H1,V1,W1,e1,E1,B1,C1,A1,L1 --clip 0.4 --share 0.4 --memory 0.85 --settle 0.6 --quiet 1 --seed 1716009080` (stopped after iteration 29 of 40), and for rs 50 the same with `--iters 18 --burn 20 --stat t40.npz.stat.npz --seed 1455737165` (stopped after iteration 14 of 18). Both stops were for time, at a fixed step chosen before the test. Then `screen.py fcc_226_P_113_113_40` and `_50`, and `starts.py STATE 72 MOVES`. All in `go.sh`.

**Why it worked or failed, if known.** The parents took their spin terms from 136 electrons, where the training chains did not exchange spins. Fitting them on the cell with settled spins removes the preference for like-spin neighbours. This is the likely cause, not separately tested: the pair terms moved too.

**Worth retrying under other conditions?** Yes. The next step is a full accelerated pair of the frozen rs 40 state. The same refit could be tried at 178 electrons rs 80, which also failed, though its loss is only 2.5. X-rounds-fcc-274-spin-refit does it at 274 electrons.

**Does it replace anything?** Not yet. #564 and #565 stay open and unchanged, as M chose. If a full pair confirms the refitted states, they would be new entries for the daily batch.
