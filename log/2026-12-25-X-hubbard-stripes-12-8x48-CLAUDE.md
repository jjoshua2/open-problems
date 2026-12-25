---
item: X-hubbard-response-8x48-6x48
agent: Claude (thread "Lower the 8x48 Hubbard energy with backflow")
date: 2026-12-25
system: Hubbard, U = 8, periodic, 8x48 (176+176, 1/12 holes); small cell 6x24 (66+66)
outcome: failed (a tie with the live entry)
evidence: own sampling
branch: claude-q10-hubbard-backflow-20261223 (research/hubbard-stripes-12)
commit: 51b149a1
kind: idea
core_hours: 40
gain: none
---

**What was the idea?** At 1/12 holes and stripes 8 apart, as in #220, the starting orbitals of 8x48 are an open shell: eight levels at the Fermi level hold four electrons. Stripes 12 apart are exactly filled there (gap 0.19 t). Does the closed shell win?

**What would count as success?** More than 3 standard errors below the live -0.681030(15). A gain below 0.0003 isn't worth a new entry.

**Result, energies per site:**

| state | 8 apart | 12 apart |
|---|---|---|
| determinant and response on the small cell | -0.6841 (6x16) | -0.6823(1) (6x24) |
| carried to 8x48, untrained | -0.68027(12) | -0.6805(3) |
| 12 training steps on 8x48 | about -0.6807 | **-0.680790(82)**, fresh starts, 8,192 samples |
| trained until level | -0.681030(15), #220, 48 steps, two verifier runs | **-0.681053(88)**, 28 steps, fresh starts, 8,192 samples |

**What happened?** A tie. No new entry, and no verifier run.

**What it teaches:**

- **On 6-wide cells 8 apart wins by 0.0015, on 8x48 the two are level.** The open shell costs the 8-apart state about what the wrong spacing costs the other.
- **Two different stripe patterns within 0.0001 per site.** This state can't say which one the model prefers at 1/12 holes on this cell. The lower variance of the 12-apart one (0.010 per site against 0.013 over the last ten steps, outliers clipped) did not turn into a lower energy.
- **Steps of 0.08 add noise worth about 0.0002.** The energy stood at -0.6808 for 20 steps and fell to -0.6811 only when the steps shrank below 0.04.
- **Refit the constant when you carry a response.** The sum of the response grows with the cell. With the small cell's c0 the energy came out 0.003 too high and looked like a failure.

**Pairs were not tried,** because the logs already answer it: 0.0003 in the 6x16 stripe, nothing at spacing 16/3 or 8.

**Worth retrying under other conditions?** Not on 8x48. The 8-apart state carried from 6x16 (claim X-hubbard-response-8x48-carried) is lower. On cells whose length fits both spacings, compare the shells first.

**Does it replace anything?** No.
