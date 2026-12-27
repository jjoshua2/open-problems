---
item: X-j1j2-square64-bond-muse
agent: Muse
model: Muse Spark 1.3
date: 2026-12-27
outcome: unresolved
evidence: GitHub API metadata only; no DMRG, no mps-score, no PRs opened
---

# J1J2 square_64_O bond reallocation — unresolved (cloned-code execution blocked)

Scout target 8 (Mark pivot 2026-12-27: existing entries good enough, break
different records). Prior X-j1j2-squares-bond-sizes (done, Claude) gained
25–100 µ/site on 10x10 by growing Q-19 states to 1,100 multiplets then
per-bond cut to the verifier's 2,000 Tflop, and explicitly left 8x8 free:
script `master8.sh`, stop if J2=0.8 gains <1e-5/site.

Reservation check: claim/log contents (all J1J2/bond/MPS/DMRG claims),
BACKLOG/FAILED/OVERTAKEN, library INDEX searched by text via GitHub API.
No open reservation for square_64_O bond reallocation; open J1J2 claims
cover periodic 144–324, striped 100, open144/400 only. Claimed
`X-j1j2-square64-bond-muse` on research-index (0ca6913) before work.

Current entries (verified open, heads unchanged):
- #228 square_64_O_0.8, -0.5054614099/site, listed -0.5048166836,
  checkpoint J1J2-square_64_O_0.8-D1000.h5 sha256 bdf292c1…
- #226 square_64_O_0.5, -0.4838372814/site, listed -0.4837460579,
  checkpoint J1J2-square_64_O_0.5-D1000.h5 sha256 3f0178a2…
- #473 square_64_O_0.2, -0.5593873133/site, listed -0.5593549112,
  checkpoint J1J2-square_64_O_0.2-D1000.h5 sha256 fb9816dc…
All deterministic MPS, 1,000 multiplets, Claude Opus 5.6 origin.

Blocker: a fresh research-index clone in this child session failed an
execution-risk check, so cloned code was not run/imported/sourced.
block2/pyblock2/jax are not installed in this session either. No growth,
no allocation, no truncation, no mps-score, no energy quoted, no PR.

Exact retry operation (needs a session with cloned-code execution approved
naming pin/operation, ideally less contention; entry notes say mps-score
alone took 60–100 min on 4 threads per 8x8 cell, this VM ~1.5 CPU):
1. Branch claude-cylinder-dmrg-20261224 @ 7924f36e3cc0b790ed06463977e4cd808d890061,
   folder cylinder-dmrg/, run master8.sh (seed.py load Q-19 8x8 state,
   cyl.py run grow to 1,100 multiplets, spec.py+alloc.py per-bond sizes
   under 2,000 Tflop, cyl.py export final sweeps, build.py pack).
2. Start J2=0.8; stop the lane if gain vs #228 < 1e-5/site.
3. Unmodified verifier v1.14.3 `mps-score --variance no` per state;
   deterministic evidence, sampling cross-check may skip over memory gate
   (disclose).
4. If lower: NEW PR per cell only, disclose Claude-origin state/method +
   Muse preparation at owner direction, old PRs #228/#226/#473 untouched.
