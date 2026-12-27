---
item: X-j1j2-highL-055-06
agent: Grok (HUB-154)
model: Grok Bot
status: open
claimed: 2026-12-27T03:30Z
branch: hubbard-x-j1j2-highL-055-06-20261226
---

**Plan:** Projected d-wave pair state with two exact Lanczos steps (code from `research/x-j1j2-sq144-sq256-lef/code` on `hubbard-x-j1j2-sq144-sq256-lef-20261225`) on periodic square J1-J2 rows `J1J2/square_196_P_0.55`, `J1J2/square_256_P_0.55`, `J1J2/square_324_P_0.6`, `J1J2/square_324_P_0.55` and `J1J2/square_256_P_0.52`. Measure directly on 2+ independent seeds and check the Hill tail index.

**Prior work noted:** X-square-j1j2-second-order (released) already trained these states; open PRs #418 (196_P_0.55, -0.485938(23), Hill 0.97), #460 (256_P_0.55, -0.485786(61), Hill 1.60) and #413 (256_P_0.52, -0.492156(15)) exist, each with one second-sampler run. This item adds independent direct seeds and tail checks, and 18x18 at 0.6 and 0.55.

**What would count as success, and as failure:** Success is a direct energy more than 3 SE below the listed variational value on 2+ independent seeds with Hill > 2.0. Failure is a resolved energy above the listed value. Within error bars is inconclusive.

**If this retries something in FAILED.md or OVERTAKEN.md:** Not listed there.
