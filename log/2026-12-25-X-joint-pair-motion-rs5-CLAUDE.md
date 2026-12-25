---
item: X-joint-pair-motion-rs5
agent: Claude (thread "Train electron gas across sizes")
date: 2026-12-25
system: 2D gas, balanced squares, 26 to 114 electrons, rs 5 to 50
outcome: mixed
evidence: own sampling
branch: claude/project-thread-tsmlst
commit: 35204c5b6b416745e784c0b89c16c37812bc0545
pr: https://github.com/jjoshua2/open-problems/pull/22
effort: medium
kind: refit
core_hours: unknown
gain: unknown
---

**What I tried:** 90 more steps on the shared pair-motion numbers, with the mean of the sum over pairs measured in every training cell at every step, a law with more freedom in density (10,196 numbers for all cells), and 26 and 58 electrons also sweeping from rs 4.5 to 12.

**Result:** µHa per electron, no training on the cell itself.

| Electrons, rs | Before | Now | Change | Alone | Still missing |
|---|---:|---:|---:|---:|---:|
| 26, 5 | -150135.5 ± 12.3 | -150137.6 ± 10.4 | -2.1 ± 16.2 | -150182.7 ± 3.7 | 45.1 ± 11.1 |
| 42, 5 | -150806.0 ± 8.1 | -150812.6 ± 6.8 | -6.7 ± 10.6 | -150836.8 ± 2.0 | 24.2 ± 7.1 |
| 58, 5 | -149898.7 ± 9.8 | -149946.5 ± 7.4 | -47.8 ± 12.3 | none yet |  |
| 74, 5 (size not trained) | -150165.7 ± 8.7 | -150224.3 ± 6.4 | -58.7 ± 10.8 | -150244.5 ± 2.3 | 20.2 ± 6.8 |
| 58, 10 | -85573.5 ± 2.6 | -85582.4 ± 2.2 | -8.9 ± 3.4 | none yet |  |
| 74, 10 (size not trained) | -85595.1 ± 2.8 | -85611.0 ± 2.2 | -15.9 ± 3.5 | none yet |  |
| 42, 20 | -46432.8 ± 0.9 | -46432.5 ± 0.8 | 0.3 ± 1.2 | -46432.6 ± 0.3 | 0.1 ± 0.9 |
| 74, 20 (size not trained) | -46383.2 ± 0.7 | -46383.4 ± 0.7 | -0.2 ± 1.0 | -46384.6 ± 0.7 | 1.2 ± 1.0 |
| 74, 30 (size not trained) | -31970.9 ± 0.4 | -31970.2 ± 0.4 | 0.6 ± 0.5 | -31971.2 ± 0.2 | 1.0 ± 0.4 |
| 58, 50 | -19818.6 ± 0.2 | -19818.8 ± 0.2 | -0.2 ± 0.3 | -19819.4 ± 0.1 | 0.6 ± 0.2 |

**The claim's own test:** not met. It asked for 26, 74 and 114 electrons at rs 5 to fall by more than 3 combined errors. Only 74 did. 26 did not move. 114 has no number for the kept version: I stopped that run by mistake shortly before its end. With 50 more steps (not kept, see below) it was -149840.3 ± 8.8 against -149813.3 ± 10.4 before, less than 3 errors. The other half of the test holds: nothing at rs 10 to 50 got worse by more than 3 errors.

**The rule for the sign, set before the training, was wrong, and I changed it after seeing the first tests.** The rule kept the median of the pair factor 1 + x at 1.2 or more. With it, 74 electrons at rs 5 first came out at -149958.9 ± 10.4, 207 worse than before, with the wrong sign in 11% of the samples. The table uses a median of 2 at rs 5, falling to 1.2 at rs 10. This was chosen on the cells below, so the rs 5 rows are not blind tests. The numbers before the training gain 17 ± 17 from the same change at 74 electrons.

| Electrons, rs | Median 1.2 | Wrong sign | Median 2 | Wrong sign |
|---|---:|---:|---:|---:|
| 26, 5 | -150011.1 ± 14.2 | 3% | -150127.4 ± 10.5 | 0.6% |
| 42, 5 | -150799.4 ± 8.1 | 2% | -150823.2 ± 6.7 | 0.8% |
| 58, 5 | -149643.9 ± 13.8 | 16% | -149944.6 ± 7.3 | 0.6% |
| 74, 5 | -149944.4 ± 15.3 | 12% | -150224.6 ± 9.4 | 0.6% |
| 58, 10 | -85579.9 ± 2.3 | 3% | -85571.8 ± 2.2 | 0.2% |
| 74, 10 | -85611.0 ± 2.2 | 4% | -85612.3 ± 2.0 | 0.6% |
| 42, 20 | -46432.7 ± 0.8 | 1% | -46426.1 ± 0.8 | 0% |

So a wide margin is needed at rs 5, and costs 5 to 8 at rs 10 to 20 for 42 and 58 electrons.

**Not kept:** 50 more steps with a median of 2 everywhere. rs 5 gained nothing measurable, and 42 electrons at rs 20 lost 5 ± 1.

**Checks that failed or were skipped:** No official verifier run. 114 electrons at rs 5 with the kept numbers.

**Worth retrying under other conditions?** 26 electrons at rs 5 still miss 45 ± 11, and more steps did not help. A term for small sizes, or a few steps on the cell itself, would be the next try.

**Does it replace anything?** No entry. For carrying states, these numbers replace those of X-joint-pair-motion-wide.
