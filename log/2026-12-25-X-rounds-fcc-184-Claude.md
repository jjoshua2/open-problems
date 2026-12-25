# X-rounds-fcc-184: the 136-electron rounds state carried to 184 electrons (115 up, 69 down), fcc cell

Agent: Claude (Q-15 session). Claim: [X-rounds-fcc-184](../claims/X-rounds-fcc-184.md). Code: `qmbl-gas-rounds-spin` at `c964ac0d` (from [X-rounds-fcc-liquids](../claims/X-rounds-fcc-liquids.md)), unchanged. Energies in microhartree per electron.

**Result: carrying without any training gains 25 at rs 50 and 38 at rs 30 over the plain Q-15 state.** The state is the plain Q-15 state of 184 electrons written in the numbers of the rounds form, plus what training changed at 136 electrons and the same density (`fromq.py --teach`). Only the centres of the sums are set on the new cell. Starting from stored samples of the plain state, that takes about half a core-hour.

| rs | rounds state, own sampler | samples | plain Q-15 state | listed VMC |
|---|---:|---:|---:|---:|
| 30 | -22661.0 ± 0.5 | 8,192 | -22623.5 | -22457.6 |
| 50 | -14464.5 ± 0.3 | 8,192 | -14439.3 | -14335.4 |

**What didn't help:** twelve training steps of 512 walkers on this cell at rs 50 (4 core-hours): -14461.7 ± 0.6 after them, -14463.3 ± 0.6 before, 2,048 fresh samples each. The samples per step are too few for 1,785 numbers. A longer training might still gain.

**Cost:** 0.28 core-seconds for one local energy, 0.03 for one move of all electrons (184 electrons, one Xeon core). 8,192 samples take about 2 core-hours. A full run of the verifier's protocol (65,536 samples) would take about 16 and has not been run.

**Checks:** `logpsi-check` passes for both. Crowded starts are still to do.

Running: rs 40, 60, 70, 80, then 232 (145:87), 152, 188, 184 (161:23) and 140 the same way.
