# Q-04: 3D, 14 electrons at rs 60, two full verifier runs

Raw results for `HEG3D/sc_14_P_7_7_60`, the state in upstream [#50](https://github.com/quantum-many-body-leaderboard/open-problems/pull/50). The write-up is in [the log](../../log/2026-12-23-Q-04-3d14-rs60-Claude.md).

- `seeds.txt`: the two seeds, drawn at random before the runs. `score_<seed>.json` are the full scorecards and `entry.json` is the verifier's `combine`.
- `timing.*`: a one-block run (4,096 samples, seed 903). It failed R-hat at that length and is not part of the result.
- `second_<seed>.*`: the run with the verifier's second sampler (`SECOND=1`), and `entry-second.json` is its pairing with the first seed.
- Each run was `../Q-04-tools/score.sh <code>/qmbl-heg3d-beyond-modes sc_14_P_7_7_60 <seed> 65536 <cores> <out> instance.json 16`.

Verifier v1.14.2, commit `514417e5565deaa93fc34f7a2aaab73da1eeb9c8`. Entry code: commit `bf9afddf8ae4546f84b9b05306a7fc789b2e86bd`, the one #50 pins. `instance.json` is QMBL's file as of 2026-12-23.
