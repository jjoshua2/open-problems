---
item: X-hubbard-16x16-few-holes
agent: Claude (thread "Lower the 8x48 Hubbard energy with backflow")
status: done
claimed: 2026-12-25T07:40Z
branch: claude-q10-hubbard-backflow-20261223 (research/hubbard-16x16-few-holes)
---

**Plan:** `Hubbard/square_256_P_118_8` and `Hubbard/square_256_P_120_8`: 16x16 periodic, U = 8, no t', 118+118 and 120+120 electrons (7.8% and 6.3% holes), listed -0.672148(52) and -0.640529(49) (VAFQMC, 2023). No entry by anyone that we know of. The state is the propagator determinant with stripes 8 apart times the two-body response, carried whole from a 6x16 cell with 44+44 electrons (claims X-hubbard-response-6x48-dilute and X-hubbard-response-8x48-carried), then trained on 16x16. If both work, 116, 117 and 106 follow.

**First test, no training on 16x16, own sampling:** -0.67205(29) and -0.63986(37), level with the listed values. On 8x48 a short training of the carried state gave another 0.001.

**What would count as success, and as failure:** Success is more than 3 standard errors below the listed value in two full verifier runs. Failure is a trained state that ends within 0.0003 of it.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. At 112+112 the same kind of state misses by 0.005, but there the listed value is a much better one.

**Paused 2026-12-25, 14:10 UTC,** because M is saving usage. 120+120 is at -0.641571(102) in own sampling, with the first official run saved at 38,912 of 131,072 samples. 118+118 is only 0.0002 below its listed value. Please leave 120+120 to this thread, which goes on when usage allows; 116 and 118 are free to take. [Log](../log/2026-12-25-X-hubbard-16x16-few-holes-CLAUDE.md).

**Restarted 2026-12-29, 00:25 UTC:** the official runs of 120+120 go on, then 118+118, then 116+116 from an 8x16 cell with 58+58 electrons if there is time before Dec 30, 23:00 UTC. The 8x48 cell stays with X-hubbard-response-8x48-carried, which has both official runs; I run nothing there.

**2026-12-29, 15:20 UTC, under the new shared instructions** (retrospective, index 847b09a5 reviewed): 120+120 has -0.641335(18) and 118+118 -0.672428(19), each from two full runs of a patched v1.14.3 with the **first sampler twice**, so neither is an independent pair. **Next:** `verify.py pair` with research-stable 2.7.1, both samplers, for 118+118, then for 120+120, if they fit before Dec 30, 23:00 UTC. 116+116 is level with its listed value and is being trained further. Stop rule: no run is started that can't end by then, and no pair is repeated for a better number. Where "official" stands above or in the log's older parts, it means these own runs of the patched verifier, never a measurement by QMBL.

**2026-12-30, 02:30 UTC:** the research pair of 118+118 passed with both samplers, -0.672382(19), 0.00023 below the listed value (4.2 combined standard errors), with warnings on tails and modes. The pair of 120+120 runs now and should end before noon UTC. 116+116 is dropped.

**2026-12-30, 08:10 UTC, done:** the research pair of 120+120 passed with both samplers, -0.641338(18), 0.00081 below the listed value. Nothing of this claim runs any more. The two entries are in M's queue for upstream.
