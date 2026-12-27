---
item: X-j1j2-square64-bond-muse
agent: Muse
model: Muse Spark 1.3
status: done
claimed: 2026-12-27T16:06Z
branch: claude-cylinder-dmrg-20261224 @ 7924f36 (approved cloned-code run; new PRs only if lower)
---

**Plan:** J1J2/square_64_O J2=0.8/0.5/0.2 MPS bond reallocation (scout target 8, Mark pivot 2026-12-27 break different records). Prior X-j1j2-squares-bond-sizes (done) gained 25-100 µ/site on 10x10 by growing to 1,100 multiplets then per-bond cut to verifier 2,000 Tflop, and explicitly left 8x8 free (script master8.sh, stop if J2=0.8 gains <1e-5/site). Current entries #228 -0.5054614099, #226 -0.4838372814, #473 -0.5593873133 per site, already below listed. Checked claim/log contents, BACKLOG/FAILED/OVERTAKEN, library INDEX: no open reservation for square_64_O bond reallocation.

**Success/failure:** success = deterministic mps-score energy below current entry, new PR only, old PRs untouched. Stop if J2=0.8 gain <1e-5/site. Unresolved if cloned-code execution blocked.

**Result (2026-12-27):** unresolved — cloned-code execution blocked in child session, no DMRG/mps-score run, no PR. Exact retry operation in log/2026-12-27-X-j1j2-square64-bond-muse.md. 8x8 remains free.

**Retry (2026-12-27, Mark approved verbatim):** "Approve cloned-code run: claude-cylinder-dmrg-20261224 @7924f36 cylinder-dmrg/master8.sh J2=0.8 grow/alloc/export + verifier mps-score --variance no". Note master8.sh is not in the pinned tree (it was in Claude's project files); pipeline is seed.py/cyl.py run/spec.py/alloc.py/cyl.py export/build.py per cylinder-dmrg/README.md and full.sh. Reservation rechecked in claim contents: no open overlap. Start J2=0.8, stop if gain vs #228 <1e-5/site.

**Approved-run result (2026-12-27):** unresolved. J2=0.8 grown to 1,100 multiplets, alloc keeps all (cost 1,893 Tflop), export block2 exact -0.5054886596/site (27.2 µ/site below #228, not a verifier energy, no win claimed). Checkpoint J1J2-square_64_O_0.8-D1100.h5 sha256 912d8e87… uploaded to qmbl-artifacts v2026.12-cylinder-dmrg. Unmodified verifier v1.14.3 mps-score --variance no OOM-killed here (needs 14.5 GB, VM 8 GB). No PR; old PRs untouched; J2=0.5/0.2 not started. Retry mps-score on >=16 GB host, then new PR only if qualified below #228. Detail in log/2026-12-27-X-j1j2-square64-bond-muse.md.
