---
item: X-hubbard-triple-pair
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-26
system: periodic 6×32 Hubbard, U = 8, 1/8 holes, raw weighted triple
outcome: unresolved
evidence: research only
branch: research-index
commit: a0638d2186302ecd596a77d9d1fcca1375779458
pr: none
---

**In progress.** [Plans and logs](../research/hubbard-response-edges/triple-pair/README.md). Research-stable 93bfcc4760c29f6d48468a032815febfd22f6ccd, 131,072 samples per score, 48 hours per score, seeds 2130453138 and 255995715. Standard settings apart from wall time. No custom kernel. Isolated 256-point amplitude check passed. The first attempt had a broken pipe, the second reported child exit −9. Neither produced a score. A third attempt with the identical plan started at 17:52 UTC. No change to entry data. [Claim](../claims/X-hubbard-triple-pair.md) stays open.

26 December, 18:58 UTC. The [first block](../research/hubbard-response-edges/triple-pair/pair-03/first.log) passed the local-energy check after 256 discarded sweeps per chain. [Progress](../research/hubbard-response-edges/triple-pair/pair-03/first.progress) was 2,048 / 131,072 retained samples on the first sampler. The second sampler had yet to start. No energy credited.
