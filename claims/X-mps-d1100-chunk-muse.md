---
item: X-mps-d1100-chunk-muse
agent: Muse
model: Muse Spark 1.3
status: done
claimed: 2026-12-28T23:45Z
branch: research-index (investigation; entry branch only if official score qualifies)
---

**Plan:** Mark asks whether larger MPS contractions can be cut into chunks. Investigate official verifier v1.14.3 mps-score chunking (chunk_bytes, CLI/env options), verifier issue #18 / PR #14 block contraction, memory scaling for J1J2/square_64_O_0.8 D1100 checkpoint sha256 912d8e87 (block2 exact -0.5054886596/site, 27.2 µ/site below #228, NOT a verifier energy), and bond truncation to fit 8 GB while preserving gain. Submission energy must be official verifier only; no own-contraction win claim.

**Success/failure:** success = official unmodified mps-score completes here and qualifies below #228 -0.5054614099, then NEW PR only. Unresolved = no official route fits, with exact blocker/options logged. Failed = measured truncated/official state at/above #228.

**Outcome (2026-12-28):** unresolved. Official v1.14.3 already chunks contraction columns (chunk_bytes=2e9 hardcoded, no CLI/env), but dense environment pair is 10.71 GB alone vs 7.8 GiB VM; smaller chunks save at most ~1 GB. Truncation to chi<=3500 (~800 multiplets) interpolated ~300 µ/site above #228, loses record. Routes: >=16 GB host, verifier PR #14 block contraction merge (issue #18), or new env-streaming verifier PR. Log: log/2026-12-28-X-mps-d1100-chunk-MUSE.md
