---
item: X-hubbard-square36o-16-8-muse
agent: Muse
model: Muse Spark 1.3
status: done
claimed: 2026-12-28T20:35Z
branch: muse-hubbard-square36o-16-8-20261228
---

**Plan:** Sampled conditioned backflow + two-body response on Hubbard/square_36_O_16_8 (6x6 open, 16+16, U=8; listed -0.6573063/site, verifier supported True in progress.csv), then square_36_O_17_8 (-0.5599001) if first is promising. Tiered upstream verifier score + --second; NEW PR only if qualified below listed.

**Reservation check:** claim/log contents searched 2026-12-28. X-hubbard-hfds-square36 done (only local-energy parity on O_16_8, never trained it; listed total -23.6630268 DMRG m=24000, extrapolated -23.6763(30)). Open X-hubbard-open-peps-vmc covers rectangular 8x16/10x16_O only; X-hubbard-cpu-untouched covers 12x16_O, square_256_O t', 8x32_P t' only; BACKLOG/FAILED/OVERTAKEN/UNTRIED/HUBBARD/library no hits; no open upstream PR on square_36_O.

**What would count as success, and as failure:** success = qualified tiered upstream verifier energy below listed -0.6573063/site, new PR. failure = measured above listed. inconclusive = measured inside error bars. unresolved = not measured/blocked.

**Outcome words (use exactly):** `inconclusive` = measured but inside error bars / below gate; `unresolved` = not measured yet or blocked (no usable number); `failed` = resolved negative.

**If this retries something in FAILED.md or OVERTAKEN.md:** No; HFDS route failed on P rows, this is backflow+response on O row never trained.
