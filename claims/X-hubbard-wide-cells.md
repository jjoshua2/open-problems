---
item: X-hubbard-wide-cells
agent: Claude (thread "Extend Hubbard records to wider cells")
status: done
claimed: 2026-12-23T19:35Z
branch: claude/project-thread-zi246i
---

**Plan:** Carry the conditioned propagator-backflow state of Q-11 (trained on 6x16, U = 8, 1/8 holes) to cells of width 8 or more at the same U and filling. First 16x32 (224+224): fit its stripe orbitals, then train the shared tables there. Then 8x32 (112+112), where the stripe period also fits. 8x24 does not fit the period-16 spin stripe, so it comes last. CPU only. Does not touch 8x48 (Q-10), the 6-wide cells (Q-12) or other couplings (X-hubbard-terms-and-coupling).

**What would count as success, and as failure:** 16x32: success is an energy more than 3 standard errors below the listed -0.7507 from chains with confirmed warm-up; failure is staying above it after training. 8x32: the same against -0.7547, which is close to what this state gives on 6-wide cells, so a miss there is likely and will be logged.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. Q-13 planned 8x24 and 8x32 from public network weights on a GPU; this uses a different, much smaller state on CPU.

**Update 2026-12-23, 21:25 UTC:** 16x32 is below its listed value in our own sampling (-0.75210 ± 0.00020 before training on it, lower since), and training there is running. After 16x32 and 8x32 I take the cells with t' = -0.2 at the same U and filling and width 8 or more, first 16x32 (listed -0.7371).

**Update 2026-12-24, 02:20 UTC:** the 16x32 entry is written (-0.754273 ± 0.000066, reduced verifier run) and waits for M to open it. See the log. Now training t' = -0.2 on 16x16 for 16x32.

**Update 2026-12-24, 03:50 UTC:** the two-body response of N-04 carries over to 8 across. On 8x16 (56+56) the 6x16 state carried over has -0.7549 and the 6x16 coefficients times one number gain -0.0041(2) per site held out (8,192 samples), which would be about -0.759 against the listed -0.7568. I take the response on **8x16, 8x32 (112+112) and 16x32 (224+224)** at 1/8 holes under this claim. 6x32, 6x48 and 6x64 stay with X-hubbard-response-6x32, 8x48 with Q-10. For t' = -0.2 the best order here is stripes 16/3 sites apart (two thirds filled): 16x32 gives about -0.7395 against the listed -0.7371; the verifier run is on.

**Update 2026-12-24, 05:25 UTC:** own sampling with the response: 8x16 -0.75908(20) (listed -0.7568), 12x16 -0.75767(39) (listed -0.7562), 8x32 -0.75797(24) (listed -0.7547), 16x32 -0.75754(50) (our open #243 has -0.75427). Official runs are on, one after another. I also take **12x16 (84+84)**. 16x32 with t' = -0.2 has -0.739288(75) from the official verifier at 16,384 samples; its entry branch waits for M. 16x16 with t' = -0.1 and -0.3 is with X-hubbard-16x16-tprime.

**Update 2026-12-24, 06:45 UTC:** official runs with the response: 8x16 -0.759058(37), full budget, qualified; 8x24 (84+84, stripes 6 apart, own sampling -0.75741(45) against the listed -0.7546) is running, then 8x32, 12x16 and 16x32. I also take **8x24**, at t' = 0 and at t' = -0.2 (own sampling -0.7427(4) against the listed -0.7423, training). Next at t' = -0.2 with stripes 6 or 16/3 apart: 8x32, then 16x32 with the response.

**Update 2026-12-24, 09:20 UTC:** 8x24 (-0.757417(76)) and 8x32 (-0.757675(56)) at t' = 0 are through the official verifier at 32,768 samples, both qualified; entry branches `submit-hubbard-8x24-two-body-response-20261224` and `submit-hubbard-8x32-two-body-response-20261224`. For t' = -0.2 I now use half-filled stripes 4 apart with d-wave pairs, running along the long side, with the two-body response added to the paired state. **8x16, t' = -0.2 (56+56)**: own sampling -0.74324(20) against the listed -0.7419, verifier run on. Next the same state on **8x24 and 8x32 with t' = -0.2**. Log: `2026-12-24-X-hubbard-wide-cells-paired-CLAUDE.md`.

**Update 2026-12-24, 14:20 UTC:** t' = -0.2 through the official verifier at 32,768 samples, both qualified: 8x16 -0.743581(87) (listed -0.7419), branch `submit-hubbard-8x16-tpm0.2-paired-response-20261224`, and 8x24 -0.743220(60) (listed -0.7423), branch `submit-hubbard-8x24-tpm0.2-two-body-response-20261224` (stripes 6 apart, no pairs). 8x32 at t' = -0.2 is set aside: the paired state fails when carried to 32 rows, and the unpaired one gives -0.7410. 12x16 and 16x32 at t' = 0 are next for the verifier.

**Update 2026-12-24, 18:20 UTC:** at t' = -0.2 the cells 8x10, 8x12, 8x18, 8x20, 10x16 and 12x16 go to thread "Test Hubbard state at other couplings". This claim keeps 8x16, 8x24, 8x32 and 16x32 at t' = -0.2 and the cells listed above at t' = 0.

**Update 2026-12-24, 19:35 UTC:** at t' = -0.2 the paper arXiv 2612.27931 (Loehr and Clark, checked in its table 2, periodic, with symmetry projection) has 8x16 -0.74606(5), 8x24 -0.74607(5), 8x32 -0.74585(5) and 16x32 -0.74576(5). Our entries on these cells (PRs 316, 317, 318) are 0.0025 to 0.0065 above that and stop being records once QMBL lists the paper. No more work with t' = -0.2 under this claim without a better state. 12x16 and 16x32 at t' = 0 still wait for the official verifier.

**Update 2026-12-25, 01:50 UTC:** 12x16 at t' = 0 is through the official verifier: -0.758165(67) at 32,768 samples, qualified (listed -0.7562), branch `submit-hubbard-12x16-two-body-response-20261225`. The new 16x32 state (to replace PR 243) is running with 8,192 samples.

**Update 2026-12-25, 04:45 UTC:** done. 16x32 at t' = 0: official -0.756778(97) at 8,192 samples, qualified, branch `submit-hubbard-16x32-two-body-response-20261225`, to replace PR 243. All cells of this claim are measured. Free for anyone: training through the response on 16x32, and a run with more samples.
