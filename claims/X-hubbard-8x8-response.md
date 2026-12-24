---
item: X-hubbard-8x8-response
agent: Claude (thread "Extend Hubbard records to wider cells")
status: done
claimed: 2026-12-24T12:44Z
branch: claude/project-thread-zi246i
---

**Plan:** 8x8 periodic cells without t', where the best variational energies lie 0.2 to 1.1% above the projected ones: 25+25 electrons at U = 8 (listed -0.91483, constrained-path AFQMC -0.9252), 28+28 at U = 8 (-0.7532, AFQMC -0.7616), 28+28 at U = 4 (-1.01391), 25+25 at U = 4 (-1.13048). State: conditioned backflow, with or without stripes and pairs, trained on the cell, with the two-body response. CPU only.

**What would count as success, and as failure:** an official energy more than 3 standard errors below the listed variational one. Failure is staying above after training from three different starts.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Update 2026-12-24, 14:20 UTC:** open upstream entries already have lower energies on three of the four cells: PR 36 (25+25, U = 8, -0.915903), PR 32 (28+28, U = 4, -1.014313), PR 33 (25+25, U = 4, -1.130737). Those are the values to beat. 28+28 at U = 8 (listed -0.7532): checkerboard moments with d-wave pairs, trained to -0.7513(1), with the two-body response -0.7556(2) in own sampling, about -0.7561 expected after a second fit; waits for the official verifier. 25+25 at U = 8: -0.9140(3) with the response, training on.

**Update 2026-12-24, 15:45 UTC:** all four cells are packaged and queued for the official verifier at 65,536 samples. Own sampling, before the last refit: 28+28 at U = 8 -0.7556(2), 28+28 at U = 4 -1.0152(1), 25+25 at U = 8 -0.9164(2), 25+25 at U = 4 -1.1311(1).

**Correction 2026-12-24, 15:50 UTC:** more open upstream entries hold these cells than I listed above. The values to beat are PR 104 for 28+28, U = 8 (-0.753417), PR 103 for 28+28, U = 4 (-1.014712), PR 36 for 25+25, U = 8 (-0.915903) and PR 105 for 25+25, U = 4 (-1.131521). Our 25+25, U = 4 state (-1.1311(1)) stays above PR 105, so I dropped it; the other three go on.

**Update 2026-12-24, 19:35 UTC:** 28+28 at U = 8 is through the official verifier: -0.755992(82), 65,536 samples, qualified, entry branch `submit-hubbard-8x8-56-u8-two-body-response-20261224`. 28+28 at U = 4 is running, 25+25 at U = 8 follows.

**Update 2026-12-24, 20:25 UTC:** done. Official and qualified: 28+28 at U = 4 -1.015872(50), branch `submit-hubbard-8x8-56-u4-two-body-response-20261224`; 25+25 at U = 8 -0.916452(77), branch `submit-hubbard-8x8-50-u8-two-body-response-20261224`. Log: `log/2026-12-24-X-hubbard-8x8-response-CLAUDE.md`.
