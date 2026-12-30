# 8×8 open TFIM h=3: fixed four-row witness screening — both obstruction gates triggered

Actual source5127dd95ef41072cbc31c09ef174b7ed650f3f31; fixed design71cf8ea12a174c53e9a67cbde2f7f0f3708f7d83 and parameter blob3f705760c330634111a6420308f5cbc846129682. Independently reproduced all15 motif counts (1561 motifs), 112 physical bonds and all256 per-spin ratios via literal full product q(s) and q(s^i), with distinct geometric pair and minimal-rectangle tetromino enumeration. Four exact directed ticks (total t):

| Fixed configuration | lower display | upper display |
|---|---:|---:|
| all-plus | −200.016304784751 | −200.016304784750 |
| checkerboard | −204.995786754562 | −204.995786754561 |
| vertical wall | −202.153068155397 | −202.153068155396 |
| horizontal wall | −200.103440686338 | −200.103440686337 |

Checkerboard local energy is at least 2.315837954561 below incumbent L−202.6799488. Hence the direct global minimum of this fixed positive q cannot improve the incumbent by .01 or at all. **This is not a lower bound on ground energy.** Sampled min is only an upper bound on min of local energies. Existing [−202.6799488,−202.492375512896]t unchanged; strong upper remains valid. No new ED, no full new bound, no q adjustment, no min-sum follow-up using same q. The positive-row method's bottleneck is rare configuration control, not average Rayleigh energy.

Author manifest Git blob d0d1477efa8a6fff6212efde7c0de67c99196ad1, code92ad346a5af667a0265d413510be69818e20ea11, receipt541a0d02f57c5a721b45c64d8eb5681cdd30cd00. Independent [checker](independent/check.py) SHA256 20117bc1a259bf5023f0593711f721f03fa9df7e40257d55849df6b6a3381a5a and [receipt](independent/result.json) f2c0c2182361ecc4dc805071d8a535d75d760440ff4db9a34d872155b36eb572, 256/256 exact comparisons and all four gate values agree. Source sign convention and original ratio literal checked. 0.035 seconds independent local run, no GPU. No Lean kernel replay. No external submission.

[Full evidence](../research/tfi-O64-h3-four-row-positive-witness-falsification/RESULT.md).