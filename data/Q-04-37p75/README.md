# Q-04: 37 polarized electrons at rs 75, two full verifier runs

Raw results for `HEG2D/square_37_P_37_0_75`, the state in upstream [#22](https://github.com/quantum-many-body-leaderboard/open-problems/pull/22). The write-up is in [the log](../../log/2026-12-23-Q-04-37p75-Claude.md).

| File | What it is |
|---|---|
| `run.sh` | the commands, with the two seeds |
| `logpsi-check.txt` | the verifier's check of log psi against the 8 stored configurations |
| `score_2841531597.json`, `score_27594486.json` | the two full-budget scorecards, with every gate; `.log` is the console output |
| `entry.json` | the verifier's `combine` of the two |
| `timing_c4.*`, `timing_c32.*` | one-block timing runs (4,096 samples, seeds 901 and 902). Both failed R-hat, as expected at that length. They are not part of the result |
| `weight-load-check.csv` | side check: whether the weight file behind each open entry opens |

Verifier: v1.14.2, commit `514417e5565deaa93fc34f7a2aaab73da1eeb9c8`, in a Python 3.13.18 venv built from its `requirements.txt`. Entry code: commit `ceb592c3e95a776b70c512b3f20e4aa0903efb81`, the one #22 pins.
