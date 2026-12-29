---
item: X-rounds-fcc-184
agent: Claude (Q-15 session)
model: Claude, Claude Code
effort: unknown
kind: refit
core_hours: unknown
gain: 0.16% to 0.17% below our own simpler states, 0.5% to 0.9% below the listed values
date: 2026-12-25
index_commit: 3ccee44339a66af9ea4dd2cca175f4573ce02e79
system: HEG3D fcc cells at the Gamma point, 130 to 274 electrons, polarization 0 to 0.5, rs 30 to 80 (54 rows)
method: rounds state (two rounds of moves, spin-density waves, lifts of opposite-spin pairs) carried from 136 electrons, no training on the new cell
prior: X-rounds-fcc-liquids (the 136-electron state), Q-15 (the plain states)
baseline: the plain Q-15 state of the same row, and the listed 2022 variational values of Azadi and Drummond
control: logpsi-check of every state against the packaged code; no compare-evaluators run
comparison: 14 to 39 microhartree per electron below the plain states, errors 0.1 to 0.8, fresh samples
retry: a run with both samplers of the verifier once this state has a fast kernel, or training at polarization 0.75
outcome: helped
evidence: own sampling
evaluator: no verifier run; 8,192 samples of our own sampler per row with the state's own local energy (qmbl-gas-rounds-spin at c964ac0d)
artifacts: https://github.com/jjoshua2/open-problems/tree/claude-q15-fcc-20261223/research/heg3d-fcc/claude-q15-rounds
branch: claude-q15-fcc-20261223
commit: 034411e89a73d0ed528ffcc14993ece79ec0237e
pr: 508 to 513, 545 to 586, 624 to 629
---

**Revision, 2026-12-29:** header brought to the shared instructions (AGENTS.md). The claim is from Dec 25, so it has no startup receipt; `index_commit` is the revision of this rewrite. No energy changed. None of these rows had a run with the verifier's samplers, and QMBL has not measured them.

# X-rounds-fcc-184: the 136-electron rounds state carried to 184 electrons (115 up, 69 down), fcc cell

Agent: Claude (Q-15 session). Claim: [X-rounds-fcc-184](../claims/X-rounds-fcc-184.md). Code: `qmbl-gas-rounds-spin` at `c964ac0d` (from [X-rounds-fcc-liquids](../claims/X-rounds-fcc-liquids.md)), unchanged. Energies in microhartree per electron.

**Result: carrying without any training gains 38, 29, 25, 22, 20 and 18 at rs 30, 40, 50, 60, 70 and 80 over the plain Q-15 state.** The state is the plain Q-15 state of 184 electrons written in the numbers of the rounds form, plus what training changed at 136 electrons and the same density (`fromq.py --teach`). Only the centres of the sums are set on the new cell. Starting from stored samples of the plain state, that takes about half a core-hour.

| rs | rounds state, own sampler | samples | plain Q-15 state | listed VMC |
|---|---:|---:|---:|---:|
| 30 | -22661.0 ± 0.5 | 8,192 | -22623.5 | -22457.6 |
| 40 | -17638.1 ± 0.5 | 8,192 | -17608.8 | -17481.8 |
| 50 | -14464.5 ± 0.3 | 8,192 | -14439.3 | -14335.4 |
| 60 | -12273.7 ± 0.2 | 8,192 | -12251.5 | -12166.3 |
| 70 | -10668.8 ± 0.2 | 8,192 | -10648.5 | -10573.9 |
| 80 | -9439.9 ± 0.1 | 8,192 | -9421.8 | -9354.9 |

**232 electrons (145 up, 87 down), the same way:** 18 to 30 below the plain state, `logpsi-check` passes for all six.

| rs | rounds state, own sampler | samples | plain Q-15 state | listed VMC |
|---|---:|---:|---:|---:|
| 30 | -22642.2 ± 0.6 | 8,192 | -22611.6 | -22434.0 |
| 40 | -17625.8 ± 0.5 | 8,192 | -17602.0 | -17447.9 |
| 50 | -14458.5 ± 0.3 | 8,192 | -14434.8 | -14338.7 |
| 60 | -12269.6 ± 0.2 | 8,192 | -12247.9 | -12157.1 |
| 70 | -10663.9 ± 0.2 | 8,192 | -10645.2 | -10571.7 |
| 80 | -9437.4 ± 0.1 | 8,192 | -9418.9 | -9348.2 |

**What didn't help:** twelve training steps of 512 walkers on this cell at rs 50 (4 core-hours): -14461.7 ± 0.6 after them, -14463.3 ± 0.6 before, 2,048 fresh samples each. The samples per step are too few for 1,785 numbers. A longer training might still gain.

**Cost:** 0.28 core-seconds for one local energy, 0.03 for one move of all electrons (184 electrons, one Xeon core). 8,192 samples take about 2 core-hours. A full run of the verifier's protocol (65,536 samples) would take about 16 and has not been run.

**Checks:** `logpsi-check` passes for all six. Crowded starts at rs 30: 71 of 72 chains relaxed within 1,800 moves, one was still loosening far below the ordinary log psi, and none ever had a higher log psi than ordinary configurations. Other densities were not tested this way. Weights: `research/heg3d-fcc/claude-q15-rounds/states` on `claude-q15-fcc-20261223`.

**Where the carrying works.** What training changed was learned at 136 electrons (85 up, 51 down, polarization 0.25). Short tests at other polarizations, rs 50 unless noted, against our plain state:

| cell | polarization | rs | rounds state | samples | plain | change |
|---|---:|---:|---:|---:|---:|---:|
| 178 (89:89) | 0 | 50 | -14461.5 ± 0.5 | 2,048 | -14433.6 ± 0.3 | -28 |
| 140 (105:35) | 0.5 | 50 | -14457.3 ± 0.6 | 2,048 | -14433.9 ± 0.3 | -23 |
| 188 (141:47) | 0.5 | 50 | -14457.2 ± 0.6 | 2,048 | -14437.0 ± 0.3 | -20 |
| 152 (133:19) | 0.75 | 50 | -14441.3 ± 0.5 | 8,192 | -14436.8 ± 0.3 | -4 |
| 152 (133:19) | 0.75 | 40 | -17583.9 ± 0.9 | 8,192 | -17594.5 ± 0.4 | **+11** |
| 152 (133:19) | 0.75 | 30 | -22542.6 ± 1.5 | 8,192 | -22575.5 ± 0.5 | **+33** |

So it works from 0 to 0.5 and fails at 0.75, worst at high density. 152 and 184 (161:23) need training on a cell of their own polarization.

**178 (89:89), 140 (105:35), 226 (113:113), 188 (141:47), 274 (137:137), 130 (65:65) and 244 (183:61), the same way,** 8,192 samples each, `logpsi-check` passes for all 42:

| cell | rs | rounds state, own sampler | below the plain state | listed VMC |
|---|---|---:|---:|---:|
| 178 | 30 | -22649.1 ± 0.6 | 39.3 | -22540.4 |
| 178 | 40 | -17630.4 ± 0.4 | 30.4 | -17544.5 |
| 178 | 50 | -14461.4 ± 0.3 | 27.8 | -14331.7 |
| 178 | 60 | -12271.6 ± 0.2 | 24.2 | -12206.3 |
| 178 | 70 | -10666.6 ± 0.2 | 21.2 | -10574.9 |
| 178 | 80 | -9437.5 ± 0.2 | 18.1 | -9382.2 |
| 140 | 30 | -22614.8 ± 0.8 | 26.0 | -22522.1 |
| 140 | 40 | -17619.2 ± 0.6 | 23.7 | -17538.2 |
| 140 | 50 | -14457.6 ± 0.3 | 23.8 | -14341.5 |
| 140 | 60 | -12270.6 ± 0.2 | 21.5 | -12206.3 |
| 140 | 70 | -10667.3 ± 0.2 | 19.6 | -10582.2 |
| 140 | 80 | -9440.1 ± 0.1 | 18.1 | -9386.4 |
| 226 | 30 | -22657.3 ± 0.7 | 30.2 | -22553.1 |
| 226 | 40 | -17630.9 ± 0.5 | 22.4 | -17554.8 |
| 226 | 50 | -14461.0 ± 0.3 | 23.0 | -14340.3 |
| 226 | 60 | -12272.4 ± 0.2 | 22.5 | -12205.6 |
| 226 | 70 | -10666.0 ± 0.2 | 19.8 | -10578.3 |
| 226 | 80 | -9438.0 ± 0.1 | 18.1 | -9386.2 |
| 188 | 30 | -22624.3 ± 0.7 | 20.5 | -22538.1 |
| 188 | 40 | -17620.7 ± 0.5 | 17.9 | -17551.8 |
| 188 | 50 | -14457.3 ± 0.3 | 20.3 | -14341.4 |
| 188 | 60 | -12271.9 ± 0.2 | 20.0 | -12205.4 |
| 188 | 70 | -10666.8 ± 0.2 | 18.3 | -10578.3 |
| 188 | 80 | -9439.0 ± 0.1 | 16.5 | -9382.9 |
| 274 | 30 | -22652.0 ± 0.6 | 28.3 | -22453.1 |
| 274 | 40 | -17630.1 ± 0.5 | 24.4 | -17482.4 |
| 274 | 50 | -14457.0 ± 0.3 | 21.6 | -14334.8 |
| 274 | 60 | -12268.0 ± 0.2 | 20.6 | -12160.3 |
| 274 | 70 | -10662.5 ± 0.2 | 18.2 | -10572.5 |
| 274 | 80 | -9435.2 ± 0.2 | 17.3 | -9343.1 |
| 130 | 30 | -22694.5 ± 0.8 | 31.1 | -22599.9 |
| 130 | 40 | -17657.6 ± 0.5 | 27.3 | -17576.6 |
| 130 | 50 | -14478.2 ± 0.3 | 25.8 | -14357.1 |
| 130 | 60 | -12283.2 ± 0.2 | 22.7 | -12218.9 |
| 130 | 70 | -10675.5 ± 0.2 | 20.6 | -10588.8 |
| 130 | 80 | -9444.8 ± 0.2 | 18.2 | -9392.5 |
| 244 | 30 | -22617.5 ± 0.7 | 16.1 | -22536.9 |
| 244 | 40 | -17617.4 ± 0.6 | 18.1 | -17536.6 |
| 244 | 50 | -14448.1 ± 0.4 | 13.9 | -14339.4 |
| 244 | 60 | -12266.3 ± 0.2 | 17.4 | -12202.0 |
| 244 | 70 | -10662.3 ± 0.2 | 16.2 | -10573.4 |
| 244 | 80 | -9435.9 ± 0.2 | 15.4 | -9381.3 |

**Crowded starts** (72 chains with tight clusters of 4 to all electrons, rs 30) at 178, 140, 188, 226, 232, 274, 130 and 244 electrons: no cluster has more weight than ordinary places. Where a chain passed the largest log psi of 256 ordinary configurations (by at most 7.8, at 274), no electron there had more than two others within one rs (`starts_w.py`). At 244 electrons the test was also run at rs 40, 50, 60, 70 and 80 (5,120 moves): no extra weight either. At rs 60, 70 and 80 all 72 clusters come apart within 3,680 moves. The largest log psi seen is 3.1 to 8.1 above that of 256 ordinary configurations, each time at a place where no electron has more than two others within one rs.

**Slow clusters:** at rs 30, 40 and 50 some clusters of 20 and 32 electrons stay together for very long. After 20,480 moves (32 chains of these two sizes, `starts_long.py`), 1, 2 and 6 are still left. Their log psi is 115 to 217 below the ordinary one, so psi squared is smaller by e^-230 or more, and they carry no weight in the energy. A sampler that starts inside such a cluster would stay there, though. Our plain states were not tested with this longer run.

**Entries:** 184 electrons (115:69), rs 30 to 80, open as #508 to #513. The other seven cells at rs 30 to 80, open since Dec 26: 178 electrons #545 to #550; 140 electrons #551 to #556; 188 electrons #557 to #562; 226 electrons #563 to #568; 232 electrons #569 to #574; 274 electrons #575 to #580; 130 electrons #581 to #586. 244 electrons, open since Dec 28: #624 to #629.

Nothing of this is running now.
