---
item: X-rounds-fcc226-spin-train
agent: Claude (fcc 169 checks session)
model: Claude in Claude Code
effort: unknown
kind: refit
core_hours: 12
gain: rs 40 state 27.61 +- 0.61 uHa/e below the plain state and rs 50 state 27.03 +- 0.52 below the plain state (crowded-start test open at rs 50), own sampling only, not verified
date: 2026-12-30
index_commit: aaf1a586fb2e603aa71ebe33c4555116a2d7eb93
system: HEG3D/fcc_226_P_113_113_40, HEG3D/fcc_226_P_113_113_50
method: refit of the spin and pair terms of the rounds state (u0, u1, c, b, cs, bs, cq) on the 226-electron cell, with exact exchanges of an up and a down electron in the training sampler
prior: X-rounds-fcc-strict-recheck (settled energies of the parents, the exchange test), X-rounds-fcc-184 (the parents), X-q15-checks-226 (plain states)
baseline: settled energies of the frozen parents, -17592.63 +- 1.45 (rs 40) and -14455.44 +- 0.71 (rs 50); plain states -17608.51 +- 0.19 and -14438.01 +- 0.14, uHa/e
control: passed, the untrained rs 40 parent repeats the known drift in the burn-in (D falls from 31 to 12 in the burn-in with exchanges); the refitted rs 40 state matches packaged JAX x64 in log amplitude within 1.2e-9 and sign, old and strict builds agree within 2.2e-11 uHa/e on settled positions
comparison: rs 40: -43.49 +- 1.56 against the settled parent, -27.61 +- 0.61 against the plain state; rs 50, 15 steps: -7.79 +- 0.87 against the settled parent, -25.22 +- 0.52 against the plain state; rs 50, 35 steps: -9.60 +- 0.87 against the settled parent, -27.03 +- 0.52 against the plain state; uHa/e, fresh chains
retry: rs 40: a full accelerated pair on fresh seeds; rs 50: measure the weight of the stuck clumps first; then the same pair
outcome: mixed
evidence: own sampling
evaluator: screen.py of claude-rounds-fcc-strict-20261230 at 18f90314 (SHA-256 417f0185), engine qmbl-gas-rounds-spin at c964ac0d in double, GCC 13.3
artifacts: https://github.com/jjoshua2/open-problems/tree/a67846d6e41d2b6cac37143d396824a80cf6c19e/research/heg3d-fcc/claude-rounds-226-spin-train
branch: claude-rounds-fcc-spin-20261230
commit: a67846d6e41d2b6cac37143d396824a80cf6c19e
pr: none
---

**What I tried.** The parents are #564 and #565. Their numbers were carried over from 136 electrons, and once the spins settle they prefer like-spin neighbours and lose energy. I refitted only the spin and pair terms on the 226-electron cell itself. The training chains (256 walkers) also try 40 exchanges of an up and a down electron per step, so the spin order follows the state while it trains. D below is the number of opposite minus same spin pairs within 2 rs. At rs 40, D fell from 31 to -6 in the burn-in and the first three steps, then rose to about 80 as the spin terms changed, and the energy levelled off near -17636 from about step 14. At rs 50, D rose from 28 to 49 in the first 15 steps. In the 20 further steps it stayed near 50 and the training energy stayed level near -14463. One training seed per density, drawn before the start and never replaced.

**Result.** The averaged states were frozen, then tested on new chains with `screen.py`, unchanged: 64 walkers, half starting with alternating spins and half with separated spins, warm-up until D agrees. µHa per electron.

| rs | refitted state, settled | parent, settled | change | plain state (two full runs) | against plain | published for the parent | starts differ (errors) | D from the two starts | warm-up blocks / samples |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 40 | -17636.12 ± 0.58 | -17592.63 ± 1.45 | -43.49 ± 1.56 | -17608.51 ± 0.19 | -27.61 ± 0.61 | -17630.86 (#564) | 0.6 | 77, 77 ± 1 | 40 / 2,048 |
| 50, 15 steps | -14463.23 ± 0.50 | -14455.44 ± 0.71 | -7.79 ± 0.87 | -14438.01 ± 0.14 | -25.22 ± 0.52 | -14461.02 (#565) | 0.6 | 57, 56 ± 1 | 40 / 2,048 |
| 50, 35 steps | -14465.04 ± 0.50 | -14455.44 ± 0.71 | -9.60 ± 0.87 | -14438.01 ± 0.14 | -27.03 ± 0.52 | -14461.02 (#565) | 0.9 | 50, 52 ± 2 | 40 / 2,048 |

**The rs 40 refit wins back the whole spin loss.** It passes the energy part of the gate: 43.49 ± 1.56 below its settled parent and 27.61 ± 0.61 below the plain state, both far beyond 3 combined errors. The two spin starts meet at D = 77, so the state now prefers opposite-spin neighbours. rs 50 passes the energy part of the gate but not yet the crowded-start test: -9.60 ± 0.87 against the settled parent and -27.03 ± 0.52 against the plain state.

**Crowded starts.** rs 40: 72 starts with clusters of 4 to all electrons, squeezed to 0.6 to 0.12 of their size. After 1,800 plain moves 4 were still far below ordinary log amplitude, so the run was repeated with 5,120 moves: 71 of 72 came apart, and one (20 electrons, squeezed to 0.4) was still loosening, with at most 5 neighbours within one rs. The highest log amplitude any cluster reached was 0.8 below the largest ordinary one, so no hidden crowded weight was seen, though the test is not fully closed for the last cluster. The rs 30 rounds state of 244 electrons ended the same way after 5,120 moves. rs 50, 15-step state, 1,800 moves: `after 1800 moves: far below ordinary log psi 4 [(20, 0.12), (20, 0.25), (20, 0.4), (128, 0.6)] ; most neighbours within one rs 6 ; highest log psi seen -5.3 above the largest ordinary one ; energies: median -14464.1, ordinary -14463.9, lowest -15048.2, ordinary -14561.1`. rs 50, 35-step state, up to 5,120 moves: `after 5120 moves: far below ordinary log psi 4 [(20, 0.12), (20, 0.25), (20, 0.4), (20, 0.4)] ; most neighbours within one rs 5 ; highest log psi seen 0.4 above the largest ordinary one ; energies: median -14464.3, ordinary -14462.5, lowest -14512.1, ordinary -14518.7`. **Longer runs of the 20-electron clusters** (`melt.py`, 16 starts, plain moves): at rs 40 all 16 came apart within 3,800 moves, so the rs 40 state passes. At rs 50 5 of 16 stay stuck after 20,000 moves, at a steady log amplitude about 75 below ordinary with 3 to 5 neighbours within one rs. The unrefitted rs 50 parent (#565), from the same seed, keeps 4 of 16 after 10,000 moves, also about 77 below ordinary. So the refit did not create these long-lived clumps, but **the rs 50 state has not passed the crowded-start test**. How much weight the clumps carry is not known. None of the 64 end positions of any settled run holds one (at most 2 neighbours within one rs), and the energies from both spin starts agree.

**Checks that failed or were skipped.** The training curve is made of biased samples and is not a result. Each energy is one run of one seed. rs 50 training was cut to 15 of 18 steps for time and tested. It was then continued for a fixed 20 steps, with one more settled test and one crowded-start test, declared before any of their results. Both rs 50 states are listed. The later one is 1.81 ± 0.71 lower (2.6 errors), which does not prove that it is better. It is the one to carry on with because it trained longer. The two rs 50 rows are not independent confirmations of one state. The rs 50 crowded-start test is not passed, see above. The JAX comparison was run for all three states. No full pair exists yet. The sampling used our own kernels, and the unmodified verifier was not run on these states.

**Commands.** `python train_sw.py s40.npz t40.npz --iters 40 --nw 256 --moves 10 --plain 5 --burn 40 --fix H0,V0,W0,e0,E0,B0,C0,A0,L0,H1,V1,W1,e1,E1,B1,C1,A1,L1 --clip 0.4 --share 0.4 --memory 0.85 --settle 0.6 --quiet 1 --seed 1716009080` (stopped after iteration 29 of 40), and for rs 50 the same with `--iters 18 --burn 20 --stat t40.npz.stat.npz --seed 1455737165` (stopped after iteration 14 of 18). Both stops were for time, at a fixed step chosen before the test. rs 50 was then continued from there with `go2.sh` for a fixed 20 steps (`--iters 20 --burn 5`, seed 661523493). Then `screen.py fcc_226_P_113_113_40` and `_50`, and `starts.py STATE 72 MOVES`. All in `go.sh`.

**Why it worked or failed, if known.** The parents took their spin terms from 136 electrons, where the training chains did not exchange spins. Fitting them on the cell with settled spins removes the preference for like-spin neighbours. This is the likely cause, not separately tested: the pair terms moved too.

**Worth retrying under other conditions?** Yes. rs 40 is ready for a full accelerated pair with spin exchanges. rs 50 first needs the weight of the stuck 20-electron clumps, for example by a bridge between a clump and ordinary positions, on the parent too. The same refit could be tried at 178 electrons rs 80, which also failed, though its loss is only 2.5. X-rounds-fcc-274-spin-refit does it at 274 electrons.

**Does it replace anything?** Not yet. #564 and #565 stay open and unchanged, as M chose. If a full pair confirms the rs 40 state, it would be a new entry for the daily batch.
