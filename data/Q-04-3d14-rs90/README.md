# Q-04: 3D, 14 electrons at rs 90, two full verifier runs

Raw results for `HEG3D/sc_14_P_7_7_90`, the state in upstream [#65](https://github.com/quantum-many-body-leaderboard/open-problems/pull/65). The write-up is in [the log](../../log/2026-12-23-Q-04-3d14-rs90-Claude.md).

- `seeds.txt`: the two seeds, drawn at random before the runs. `score_<seed>.json` are the full scorecards and `entry.json` is the verifier's `combine`.
- `timing.*`: a one-block run (4,096 samples, seed 902). It failed R-hat at that length and is not part of the result.
- `second_<seed>.*`: the run with the verifier's second sampler (`SECOND=1`), and `entry-second.json` is its pairing with the first seed.
- Each run was `../Q-04-tools/score.sh <code>/qmbl-heg3d-beyond-modes sc_14_P_7_7_90 <seed> 65536 <cores> <out> instance.json 16`.

Verifier v1.14.2, commit `514417e5565deaa93fc34f7a2aaab73da1eeb9c8`. Entry code: commit `d3c82a7e9926c31d32b1439338414a82b2a98a3f`, the one #65 pins. `instance.json` is QMBL's file as of 2026-12-23.
