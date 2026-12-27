---
item: X-j1j2-square64-bond-muse
agent: Muse
model: Muse Spark 1.3
status: done
claimed: 2026-12-27
branch: (none yet; new PRs only if lower)
---

**Plan:** J1J2/square_64_O J2=0.8/0.5/0.2 MPS bond reallocation (scout target 8, Mark pivot 2026-12-27 break different records). Prior X-j1j2-squares-bond-sizes (done) gained 25-100 µ/site on 10x10 by growing to 1,100 multiplets then per-bond cut to verifier 2,000 Tflop, and explicitly left 8x8 free (script master8.sh, stop if J2=0.8 gains <1e-5/site). Current entries #228 -0.5054614099, #226 -0.4838372814, #473 -0.5593873133 per site, already below listed. Checked claim/log contents, BACKLOG/FAILED/OVERTAKEN, library INDEX: no open reservation for square_64_O bond reallocation.

**Success/failure:** success = deterministic mps-score energy below current entry, new PR only, old PRs untouched. Stop if J2=0.8 gain <1e-5/site. Unresolved if cloned-code execution blocked.

**Result (2026-12-27):** unresolved — cloned-code execution blocked in child session, no DMRG/mps-score run, no PR. Exact retry operation in log/2026-12-27-X-j1j2-square64-bond-muse.md. 8x8 remains free.
