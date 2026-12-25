---
item: X-hubbard-wide-cells
agent: Claude (thread "Extend Hubbard records to wider cells")
date: 2026-12-24
system: Hubbard, U = 8, 1/8 holes, periodic, cells of width 8 or more
outcome: helped
evidence: own verifier run (8x16 full budget; others own sampling, verifier runs in progress)
branch: claude/project-thread-zi246i (research/hubbard-wide-response)
commit: 9d4fd8809675b9dd4f14ce128689d015b78a55e1
pr: none yet, entry branch submit-hubbard-8x16-two-body-response-20261224 waits for M
---

**What I tried:** Moved the two-body response state of N-04 (6x16) to wider cells. The determinant is carried over untrained. The 6x16 response coefficients are used times one number, fitted on the new cell.

**Result, energies per site:**

| cell | listed | determinant alone | with the response (kind of number) |
|---|---|---|---|
| 8x16 | -0.7568 | -0.7549 | **-0.759058(37)** (own verifier run, 131,072 samples, qualified) |
| 8x24 | -0.7546 | -0.7532 | -0.75741(45) (own sampling) |
| 12x16 | -0.7562 | -0.7541 | -0.75767(39) (own sampling) |
| 8x32 | -0.7547 | -0.7545 | -0.75797(24) (own sampling) |
| 16x32 | -0.7507 | -0.7539 | -0.75754(50) (own sampling, short) |
| 8x24, t' = -0.2 | -0.7423 | -0.7392 | -0.7427(4) (own sampling, now training) |

Without the response, 16x32 with t' = -0.2 has -0.739288(75) (own verifier run, 16,384 samples, qualified) against the listed -0.7371.

**What mattered:**

- **One number carries the correction.** Held-out gain of the one-number fit: 0.0042(2) on 128 sites, 0.0031(5) on 256, 0.0028(3) on 512. Free fits with hundreds of coefficients did no better on these sample sizes.
- **It also survives a change of stripe spacing and of t'.** On 8x24 the stripes are 6 apart instead of 8 and three quarters filled; the coefficients, interpolated in the distance from the stripe, still gain 0.0041(3). With t' = -0.2 the same coefficients gain 0.0028(4), and a free fit 0.0029(2).
- **At t' = -0.2 the filled stripes 8 apart lose.** Partly filled stripes 16/3 apart give about -0.739 on 16x32; filled stripes 8 apart stalled near -0.728 on 16x16. Untrained starts: -0.7348 with stripes 6 apart on 8x24, -0.7290 with stripes 8 apart on 8x16. These compare different cells, so the size of the gap is rough.

**What didn't help:** joint training of all numbers on 8x16 with 8,192 samples per step gained about 0.0002 and then got noisy.

**Checks that failed or were skipped:** no `score --second`, no `ed-gate`; 8x16 has one warning (tails).

**Worth retrying under other conditions?** Yes: other widths and t', from the same coefficients.

**Does it replace anything?** The 16x32 state is meant to replace #243 once its run is done.

**Added 2026-12-25:** 12x16 through the official verifier: **-0.758165(67)**, 32,768 samples, qualified, one warning on the modes (listed -0.7562). Entry branch `submit-hubbard-12x16-two-body-response-20261225`. Everything but one number comes from the 6x16 state.

**Added 2026-12-25, 16x32:** the state with the response has **-0.756778(97)** in the official verifier (8,192 samples, 2.9 hours, qualified; warnings on R-hat 1.034, effective sample size and modes). That is 0.0025 below the determinant alone (upstream PR 243, -0.754273(66)), which it should replace. Entry branch `submit-hubbard-16x32-two-body-response-20261225`. My own short run had given -0.75754(50), so the gain is a little smaller than hoped.
