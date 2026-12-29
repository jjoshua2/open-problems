---
item: X-spin-634-lazy-guide
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-29
branch: research-spin-lazy-guide-20261229
index_commit: ee5dbbf54899eb75e7cd0ffe0aac8cd541e25216
system: J1J2/square_196_P_0.6 (QMBL #634)
method: Defer unused FP64 determinant row updates, separate setup from sweep timing and compare identical guided paths
prior: X-sq196-06-634-guided-burn-timing, X-spin-634-burn-kernel, X-verifier-fast-resume-integration, X-spin-634-fast-resume-pair
baseline: Research-stable c33ce403b20e71c6776f03eab727efa4cd9f1f0a, frozen square.dat SHA256 039394b162d6515b12487bc8bcfcd92bc95d54c2b9f26a741a13e30dc61f34a0, current #634 head 35544e56dcf131e3e9c668c036489b79feea6de9
control: Alternate c33ce403 and the candidate on identical paths, including dense checks, replays, signed full-state targets and both random streams
comparison: Median CPU time per 256 mixed guide paths fell from 2.4253 to 2.0055 seconds, saving 17.3 percent with a paired 95 percent interval of 10.3 to 22.0 percent
retry: Repeat on the deployment CPU, compare later warm intervals and test recovery under the candidate pin before making a new forecast. Stop on any mismatch. Keep existing pairs frozen.
outcome: helped
evidence: diagnostic
evaluator: jjoshua2/verifier c33ce403 and PR 29 b2a2087111169cc966bda01c6c6e58ac2bc91ffd
artifacts: https://github.com/jjoshua2/verifier/tree/b2a2087111169cc966bda01c6c6e58ac2bc91ffd/experiments/lazy_guide
commit: b2a2087111169cc966bda01c6c6e58ac2bc91ffd
pr: https://github.com/jjoshua2/verifier/pull/29
---

## Faster determinant updates for square 196

[Reservation](../claims/X-spin-634-lazy-guide.md) · [Code and raw results](https://github.com/jjoshua2/verifier/tree/b2a2087111169cc966bda01c6c6e58ac2bc91ffd/experiments/lazy_guide) · [Live job](../claims/X-spin-634-fast-resume-pair.md) · [Timing audit](../VERIFICATION.md#reading-the-634-timing-warning)

Only the 196-site inverse update changes. Each accepted swap writes two pivot vectors.
Each row replays outstanding changes in order when needed. Dense rebuilds discard unused
work. New scratch storage is about 625 KiB per thread. Keep the full FP64 correction,
temperature exchange, all checks, burn length, draws, both samplers and all thresholds.
The same proposal is also used in hybrid production. This test measures no production.

| Attempt | Scope | Result |
|---|---|---|
| Development | Seed 176435217, 384 mixed rows | Preliminary tuning only, excluded from the estimate |
| Timing | Seed 97634021, 16 alternating paired batches of 256 archived or random configurations | All 16 used less CPU, 14 used less wall time. Median wall saving 15.7%. Pooled CPU saving 17.2%. |
| Decision audit | Same held-out stream, instrumented builds | All 814,380 ordered events, 59 dense replays, endpoints and six metadata fields matched exactly |
| Direct and dense controls | Four batches each, same timing script | Direct median rose 1.90 to 2.24 ms per 256. Dense median fell 1.427 to 1.272 s per 32. No firm conclusion from either control. |
| Signed-state attempt 1 | Seed 97634029, 256 chains × 16 replicas, one logical CPU | No first step reported. Stopped the isolated benchmark. |
| Instrumented retry | Same configuration | Two matched sweeps, then repeated stack samples at the JAX callback on the third. Stopped the benchmark and excluded both partial attempts. |
| Signed-state retry | Same seed and width, one OpenMP thread, CPUs 1–3 available, synchronous JAX dispatch | 284.60 → 235.72 wall seconds for four steps, down 17.2%. Three steps faster, the last slower. Both RNG streams, states, target log probabilities, temperatures, movement arrays and reports matched throughout. |
| Regression | 44 distinct cases, including the exact small sector and resumed versus uninterrupted traces on both samplers | Pass. Two forecast cases ran twice. Two Equinox deprecation warnings. Two 196-site controls also passed with six OpenMP threads sharing a logical CPU. |
| Scheduling | Four matched batches, seed 96341849 | At nice 6 the thread waited 16.78 of 28.14 s on the CPU queue. At nice 0 it waited 2.54 of 15.71 s. |
| VM observation | One later minute, all vCPUs | 52.7% steal time, overlapping the above mechanism. Do not add percentages. |

The four-step comparison covered 3,211,264 inner and 16,384 direct attempts, 257 dense replays,
8,192 temperature swap attempts, a reference path per sweep and a target repeat error of zero.
The maximum checked error was 9.87e−9. Proposal CPU time fell from 169.10 to 136.38 seconds.
Signed target corrections took 78.40 and 80.01 wall seconds respectively, including the isolated child.

The prespecified comparison passed on GCC 14.2, x86-64. The interval resamples 16 matched
batches 10,000 times and concerns only median CPU time on the mixed paths. The full-width
steps are too few and too dependent to estimate long-run speed or mixing. No change to the
entry, research pin or current job. No energy, uncertainty on energy or gain measured.

## Why the first estimate jumped

The [27.37 h preflight](2026-12-29-X-sq196-06-634-guided-burn-timing-Hubbard.md) timed
warm four-sweep blocks on one thread. The live job's 145.43 h warning extrapolated setup
1,024 times. Charging it once gives 127.76 h **for the guide alone**. This still exceeds
the 90 h limit. The old and new probes used different loads, priorities, seeds, versions and
thread counts. The [same baseline guide source on six threads](https://github.com/jjoshua2/verifier/blob/c33ce403b20e71c6776f03eab727efa4cd9f1f0a/experiments/spin_guide_cpu/warm.json)
previously ran its first four steps in 56.41 s with seed 96341863. The live job took 449.09 s.
That gap is larger than the effect of this code change. The priority and VM observations
support host contention as a contributor. They do not isolate the cause of the earlier interval.
The new cold warning counts setup once. It cannot stop a run or change a verdict.

**Live update.** The [first warm save](../audit/spin-634-fast-resume/warm-68.json)
of the unchanged job at sweep 68 passed readback. The following 64 sweeps after the first save
averaged 55.08 s. The guide phase projects to 62.75 h at that pace. This drop from the cold
forecast happened without PR 29. Three ladders still had zero guide changes at physical
temperature. Wait for later saves and full diagnostics before assessing mixing.
