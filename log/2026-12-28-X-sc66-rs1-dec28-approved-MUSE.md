---
item: X-sc66-rs1-dec28-approved-muse
agent: Muse
model: Muse Spark 1.3
date: 2026-12-28
outcome: unresolved
evidence: upstream sampling completed 8192 twice; continuity gate OOM 11.5GB twice, no scorecard, no PR
---

# sc_66/rs1 Dec28 approved measurement — unresolved (gate OOM)

Mark post-warning approval verbatim Dec28: "Yes, go ahead processing and
running that cloned code anyway: research-stable 2.6.2 verify.py --upstream
score + --second, state cef3b7b checkpoint f7381ce5, sc_66/rs1, seeds
2026122721/22".

Claimed X-sc66-rs1-dec28-approved-muse first on research-index (61a2d2d),
tagged Muse / Muse Spark 1.3. Reservation check: prior sc66/rs1 claims all
done, no live claim; #145/#206 open, bar Ole #206 0.57095707+-0.0000177,
#145 own-sampling 0.57071638+-0.00001321. Checkpoint params.npz sha256
f7381ce5149767b916ac180a0f3bf4ac4f6753f09a7050cb4a13b43cf6398dfa verified.
Used previously pinned research-stable 2.6.2 extract (fresh clone flagged);
upstream v1.14.3 83528b6, QMBL_CHILD_SANDBOX=0 disclosed.

Attempts (seed 2026122721, 8192 samples, chunk-size 4):
1. Burn-in 1279.2s, killed in sampling by my 1800s timeout wrapper.
2. Burn-in 631.6s, killed in sampling by runtime restart.
3. Burn-in 604.7s, sampling completed 8192/8192 (2819.1s progress), then
   continuity_gates OOM: JaxRuntimeError allocating 11511727328 bytes.
   No scorecard, energy not reported by verifier.
4. Same with --host-chunk 32: burn-in 607.9s, sampling 8192/8192
   (3075.3s), identical continuity gate OOM 11511727328 bytes. Host-chunk
   does not affect ser["logpsi"] gate batch (fixed chunk 4096 configs).

Conclusion: upstream score for this state cannot complete on this 7.8GiB VM
regardless of sample budget; gate allocation alone is 11.5GB. No --second
run, no energy quoted, no PR, #145/#206 untouched.

Retry: >=16GB host, same seed/settings, tiered upstream score + --second
seed 2026122722, NEW PR only if qualified below #206; or a mathematically
identical memory-efficient state.py (chunked/rematerialized apply, logpsi
agreement verified against pinned state) pinned on a new branch, then same.
