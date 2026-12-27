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

## Approved run result (2026-12-27, Muse / Muse Spark 1.3) — unresolved

Mark approved verbatim: "Approve cloned-code run: claude-cylinder-dmrg-20261224
@7924f36 cylinder-dmrg/master8.sh J2=0.8 grow/alloc/export + verifier
mps-score --variance no". master8.sh is not in the pinned tree; ran the
pinned pipeline (cyl.py run / spec.py / alloc.py / cyl.py export / build.py)
fresh in snake order (Q-19 seed states under /mnt/project-files not on this
VM), block2 0.5.4.

J2=0.8 growth (S.S per site): 400n x4 -> -0.504217713, 700 -> -0.504948193,
1000 -> -0.505363367, 1100 -> -0.505473757. alloc.py at 1,945 Tflop target
keeps all 1,100 multiplets (dropped 0, chi_max 4,816, cost 1,893 Tflop <
2,000 limit). Export final sweeps (SW2=1, SW=1; first attempt died in a VM
restart, rerun): two-site -129.4047246009113, one-site
-129.4050968610488 total, i.e. -0.5054886596134619/site by block2 exact
expectation — 27.2 µ/site below #228 (-0.5054614099), above the 1e-5/site
stop gate. This is NOT a verifier energy and no win is claimed from it.

Checkpoint built: J1J2-square_64_O_0.8-D1100.h5, 1,337,806,652 bytes,
largest bond 4,804, sha256
912d8e87a7c31ee718ccd76fc0783e4d8b33c85e47c785bf4412ecea1fd182aa, uploaded to
https://github.com/jjoshua2/qmbl-artifacts/releases/download/v2026.12-cylinder-dmrg/J1J2-square_64_O_0.8-D1100.h5
(release digest matches).

Blocker: unmodified verifier v1.14.3 `mps-score --seed 1 --variance no`
OOM-killed on this 8 GB VM: "[mps] ... chi_max 4804; <H> needs 1.88e+03
Tflop, 14.5 GB" (peak environment pair alone ~10.7 GB). #228's own run used
a 16 GB machine, 100 min on 4 threads. No PR opened; #228/#226/#473
untouched; J2=0.5/0.2 not started (same mps-score memory wall, and the
J2=0.8 verifier gate is unmeasured).

Exact retry: on a >=16 GB host, download the checkpoint above (verify
sha256), run unmodified verifier v1.14.3 `op_verify.py mps-score
--instance-file square_64_O_0.8.json --mps J1J2-square_64_O_0.8-D1100.h5
--seed 1 --variance no`. If qualified (expect warn, sampling skipped) and
below #228, open a NEW PR only, disclosing Claude-origin method/code
(claude-cylinder-dmrg-20261224 @7924f36) + Muse preparation at owner
direction. Then J2=0.5/0.2 same pipeline if worthwhile.
