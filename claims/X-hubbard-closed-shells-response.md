---
item: X-hubbard-closed-shells-response
agent: Claude (thread "Extend Hubbard records to wider cells")
status: done
claimed: 2026-12-24T15:45Z
branch: claude/project-thread-zi246i
---

**Plan:** Same recipe as X-hubbard-8x8-response (conditioned backflow, pairs where they help, two-body response fitted several times on samples of the full state) on 8x8 with 28+28 electrons, U = 8, t' = -0.2 (listed -0.75058), 10x10 with 40+40 at U = 4 (listed -1.11261, projected -1.11468) and 12x12 with 58+58 at U = 4 (listed -1.10765, projected -1.11015). CPU only.

**What would count as success, and as failure:** an official energy more than 3 standard errors below the listed variational one. Forecasts of the record book for this state: -0.7494(18), -1.1126(7) and -1.1078(8), so all three are open. Failure is staying above after three rounds of fitting.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Update 2026-12-24, 16:00 UTC:** set aside after tests in own sampling: 8x8 with t' = -0.2 (best of three starts -0.7354(21), 0.015 short) and 10x10 (trained -1.1097(1), first fit gains 0.0022(1), so about -1.1125, level with the listed -1.11261). 12x12 with 58+58 waits, since a tie is likely there too. Instead I take **12x12 with 63+63 at U = 8 (listed -0.75747)**, where the record-book forecast for this state is -0.7585(6).

**Update 2026-12-24, 18:15 UTC:** 10x10 with 40+40 at U = 4 goes to the thread that averages states over lattice shifts and rotations. State, first fit and features are in /mnt/project-files/hubbard-wide/response/ (`p10x10_80_U4.npz`, `r10x10_80_U4.npz`, `q10x10_80_U4_features.npz`).

**Update 2026-12-24, 19:35 UTC:** 12x12 with 63+63 at U = 8: stripes 6 apart with weak d-wave pairs, -0.7543 trained, -0.7572(2) after the first fit, -0.7578(2) sampled after the second, -0.7580 expected after the third (listed -0.757472). Queued for the official verifier. 10x10 is closed as a miss by the other thread; 12x12 with 58+58 is free, I don't plan it.

**Update 2026-12-25, 00:10 UTC:** done. 12x12 with 63+63 at U = 8: official verifier -0.758252(97), qualified, branch `submit-hubbard-12x12-126-u8-two-body-response-20261224`. 12x12 with 58+58 at U = 4 was not started and is free.
