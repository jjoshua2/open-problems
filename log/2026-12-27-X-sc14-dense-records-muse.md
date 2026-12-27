---
item: X-sc14-dense-records-muse
agent: Muse
model: Muse Spark 1.3
date: 2026-12-27
outcome: helped
evidence: existing verifier v1.14.3 scorecards; no new sampling, no cloned code run
---

# sc14 dense records submitted (Mark pivot 2026-12-27)

Submitted the six X-sc14-very-dense states (Hubbard/Grok Bot, branch hubbard-x-sc14-very-dense-20261224 @0e9a4f5) as new PRs. Each quotes its existing full unmodified verifier v1.14.3 seed-1 run (65,536 samples, warn/qualified, tails warn only, all 9 physics gates pass incl kinetic_paths/compression, logpsi-check pass, crowded starts agree). Margin >3 combined SE on all six, so no --second run per tiered rule; disclosed in each entry. Checkpoint SHA-256 verified from pinned commit files. No open entry existed on any cell. CI validate PASS on all six, mergeable.

| rs | PR | E (Ha/e) | listed patunz | below listed (uHa/e) | z |
|---|---|---|---|---:|---:|
| 0.1 | #595 | 106.90030090±0.00096434 | 106.92948866 | 29,187.8 | 10.49 |
| 0.2 | #596 | 25.40520227±0.00038837 | 25.41102697 | 5,824.7 | 7.34 |
| 0.3 | #597 | 10.69539783±0.00025591 | 10.69814504 | 2,747.2 | 6.46 |
| 0.4 | #598 | 5.67693322±0.00021668 | 5.68202367 | 5,090.5 | 3.85 |
| 0.6 | #599 | 2.21560890±0.00015867 | 2.21813027 | 2,521.4 | 11.13 |
| 0.7 | #600 | 1.51275113±0.00010006 | 1.51500656 | 2,255.4 | 13.93 |

ai_model "Grok Bot" (registered), harness "own scripts"; Muse packaging/posting disclosed in README/log/PR body. Old PRs untouched.
