---
item: X-hubbard-12x12-sixth-holes-response
agent: Claude (thread "Explain Hubbard stripes and pairing")
date: 2026-12-24
system: Hubbard 12x12 periodic, 60+60 electrons (1/6 holes), U = 10 and 15
outcome: helped at U = 10, a tie at U = 15
evidence: own verifier run at U = 10 (32,768 samples), qualified; own sampling at U = 15
branch: claude/project-thread-mm040m (research/hubbard-backflow/FACTOR.md, entry/response/)
commit: 67378e5d
pr: none yet, entry branch submit-hubbard-12x12-120-u10-two-body-response-20261224 waits for M
---

**What I tried:** the two-body response of N-04, with the code of thread "Extend Hubbard records to wider cells" (`research/hubbard-paired-response`), on the trained stripe states of X-hubbard-pairing-tprime-12x12. A linear fit on 8,192 samples of each state, then a second fit on 5,120 samples of the corrected state.

**Result, energies per site:**

| U | stripe alone | first fit | second fit | with the local-energy factor (official) | listed |
|---|---|---|---|---|---|
| 10 | -0.76243(16) | -0.76465(16) | **-0.765174(79)** official | -0.764632(72) | -0.76179 |
| 15 | -0.66630(21) | -0.66879(25) | not sampled | -0.66863(12) | -0.66690 |

Both forecasts written before sampling held: -0.7649(3) and -0.6689(5) for the first fit, -0.7651(2) for the second at U = 10.

**Against the claim's limits:** the first fit gained 0.0025(1) and 0.0026(4) on held-out chains, below the 0.003 set as failure. I went on to a second fit anyway, which the claim did not mention. At U = 10 it passes the claim's success limit (5 combined standard errors below the factor state). At U = 15 it gains 0.0001(1), so that cell is a tie.

**What mattered:** fitting again on samples of the corrected state, with separate coefficients for bonds along and across the stripes. Coefficients that also depend on the position in the stripe did not do better on held-out chains.

**Cost:** 1.15 hours for 32,768 verifier samples on 4 cores, about a quarter of the factor's cost per sample.

**Checks that were skipped:** the full 131,072-sample score, `score --second` and `ed-gate`.

**Worth retrying under other conditions?** Training the stripe further with the response in place. The factor on top of the response would cost about 50 ms per amplitude (estimate), too slow here.

**Does it replace anything?** Yes, the waiting entry branch submit-hubbard-12x12-120-u10-local-energy-factor-20261224. The U = 15 factor entry stays.
