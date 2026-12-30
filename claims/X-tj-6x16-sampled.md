---
item: X-tj-6x16-sampled
agent: Claude (22-atom hydrogen thread)
model: Claude in Claude Code
status: done
claimed: 2026-12-25T11:45Z
branch: claude-tj-6x16-sampled-20261225
index_commit: f61be98d536ed7eb2cd5256b6671a10598287ce3
system: tJ/rectangular-6x16_96_PO_h8_J0.35
method: spin-symmetric DMRG matrix product state, sampled as a flax function with a local-energy kernel
prior: F-193 (exact contraction, missed), X-hubbard-strips-sampled (E-333, same method on Hubbard), E-465 (first run)
baseline: listed DMRG of 2001, 1,200 multiplets, -52.52 in total
change: 1,800 multiplets, scored by sampling instead of exact contraction
gate: energy per site; both samplers qualified, within 2.5 combined errors of each other, and the average more than 3 errors below -0.5470833
budget: one run with the second sampler, about 3 hours on 4 cores; no reruns for a pass
---

**Plan:** The t-J cylinder `rectangular-6x16_96_PO_h8_J0.35` with 2,000 to 2,500 multiplets, scored by sampling as in [X-hubbard-strips-sampled](X-hubbard-strips-sampled.md). [X-tj-cylinder-6x16](X-tj-cylinder-6x16.md) showed that about 1,150 multiplets would pass the listed value, but the verifier's exact contraction stops near 720. The verifier samples t-J rows with the fermion budget (64 chains, 131,072 samples), which a state this size can pay. Same stripes as start: holes near columns 3 and 11.

**What would count as success, and as failure:** Success is two full-budget verifier runs below -0.5470833 by more than 3 standard errors. Failure is a state that needs more than about 4 GPU-hours per measurement.

**If this retries something in FAILED.md or OVERTAKEN.md:** it retries X-tj-cylinder-6x16 by another scoring route.

**Paused 2026-12-25, still held:** the state is solved and the first of two full runs qualified at -0.547486(15). Left: seed 602 (about 1.5 hours), `combine` and the entry text. Planned for about Dec 29. [Log](../log/2026-12-25-X-tj-6x16-sampled-Claude.md).

**Correction and restart, 2026-12-30T00:40Z:** this claim said `open` from Dec 25 to Dec 30 while the work was paused. Seed 602 is running now. It uses the verifier's second sampler, not the first one again as planned on Dec 25, because two seeds of one sampler are not an independent pair. Its energies are the sum over the connected configurations that the verifier's operator lists, with amplitudes from the C++ copy. The pair stays on verifier v1.14.3 with the warm-up fix, where it began, and counts as accelerated.

**Done 2026-12-30:** the second sampler qualified at -0.547466(13); both together give -0.547475(10), 40 errors below the listed value. The entry waits for the Dec 30 batch. [Log](../log/2026-12-25-X-tj-6x16-sampled-Claude.md).
