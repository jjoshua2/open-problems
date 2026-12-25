---
item: X-hubbard-12x12-sixth-holes-low-u
agent: Claude (thread "Extend Hubbard records to wider cells")
date: 2026-12-24
system: Hubbard, 12x12, 60+60 electrons, t' = 0, U = 6, 4 and 2, periodic
outcome: helped
evidence: qualified official-verifier scores for all four states marked official below (32,768 samples each)
branch: claude/project-thread-zi246i (research/hubbard-paired-response)
commit: a5d87d62e58d89d4aea243501404c7eb2f941324
pr: none yet; entry branches submit-hubbard-12x12-120-{u6,u4,u2}-two-body-response-20261224 and submit-hubbard-12x12-120-u6-no-stripes-two-body-response-20261225 (to replace upstream PR 353)
effort: high
kind: idea
core_hours: 60
gain: 0.51
---

**What I tried:** The conditioned backflow on stripes 6 apart, with tables taken from the U = 10 and 15 states of thread "Explain Hubbard stripes and pairing" on a straight line in U, trained here, then the two-body response of N-04 fitted on samples of the trained state and again on samples of the full state.

**Result, energies per site:**

| U | listed | trained, no response | first fit | later fit |
|---|---|---|---|---|
| 6 | -0.92516 | -0.9260(2) | -0.9286(2) | **-0.929155(63)**, official verifier, qualified |
| 4 | -1.0751 | -1.0741(1), 30 steps | -1.0763(1) | -1.0765 expected |
| 2 | -1.2950 | -1.2946(1), 90 steps | -1.29573(6) | -1.2960 expected |
| 4, no stripes | -1.0751 | -1.0752(1), 30 steps | -1.0777(1) | **-1.077833(48)**, official verifier, qualified |
| 2, no stripes | -1.2950 | -1.2958(1), 20 steps | -1.29670(5) | **-1.296682(19)**, official verifier, qualified |
| 6, no stripes | -0.92516 | -0.9255(2), 20 steps | -0.9294(2) | **-0.929887(74)**, official verifier, qualified |

**Stripes are the wrong order at weak coupling.** A start without stripes or moments, with a weak d-wave pair field (0.02 at U = 4, 0.01 at U = 2) and the same tables, has before any training of its own -1.0745(10) at U = 4 and -1.2952(4) at U = 2: as low as the trained striped state at U = 4 and 0.0006 lower at U = 2. Trained and with the response, the state without stripes is 0.0013 lower at U = 4 and 0.0010 lower at U = 2 (own sampling, table above). Both are through the official verifier; the striped packages at U = 4 and 2 are withdrawn. On the 288-site cells thread "Lower 288-site Hubbard energies" sees the same at U = 4 and 2, and both orders level at U = 6. At U = 6 the other thread trained the state without stripes on 12x12: level or slightly higher without the response (-0.9255(2) against -0.9260(2)), but lower with it (-0.9294(2) against -0.9286(2) after the first fit). So the response, not the trained state alone, decides which order is lower. The official runs confirm it: -0.929887(74) without stripes, -0.929155(63) with.

**What mattered:** more training under the response pays at U = 2: 40 steps more gained 0.0007, all of which stayed after the fit.

**Checks that failed or were skipped:** `score --second`, `ed-gate` and the full-budget score were not run. The verifier warns about the tails and the modes at U = 6.

**Worth retrying under other conditions?** Yes: U = 8 and 10 without stripes, to find where stripes set in at 1/6 holes; always compare after the response.

**Does it replace anything?** The U = 6 state without stripes replaces our striped one (upstream PR 353).
