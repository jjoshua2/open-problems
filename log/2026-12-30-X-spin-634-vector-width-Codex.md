---
item: X-spin-634-vector-width
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-30
index_commit: f7773dd767286ad20a3f8fc023068f81ec3ca43b
system: J1J2/square_196_P_0.6 (QMBL #634)
method: Test a CPU vector width matching the compiled target for the square 196 inverse and panel products
prior: X-spin-634-pivot-scan, X-spin-634-lazy-guide, X-spin-634-burn-kernel
baseline: Verifier #34 1269ce378b34cf7d86f2079988247e9066d0df5d, signed state f6b0b5d874c2d1c7f3eb075d57172647de68944b. GCC 14.2 x86-64-v3 target on an AVX512 host
control: Identical decisions and outputs in 2048 matched paths and four signed full-width steps. The host-native AVX512 shared library stayed byte-identical
comparison: CPU median 2.8279 to 0.2613 seconds per 128 paths on the x86-64-v3 target. Savings 90.76 percent, paired 95 percent interval 89.37 to 91.12 percent
retry: Repeat on the destination CPU and compiler before projecting time. Give JAX several logical CPUs for the signed-state benchmark
outcome: helped
evidence: diagnostic
evaluator: jjoshua2/verifier 31c14041731815f7d79a9d093c18a636c790165b compared with 1269ce378b34cf7d86f2079988247e9066d0df5d
artifacts: audit/spin-634-pivot-scan/width-checks.json and verifier experiments/vector_width
branch: research-spin-pivot-20261230
commit: 31c14041731815f7d79a9d093c18a636c790165b
pr: https://github.com/jjoshua2/verifier/pull/34
---

## Choosing the vector width in the 196-site guide

[Protocol](../claims/X-spin-634-vector-width.md) · [Older instruction control](2026-12-30-X-spin-634-pivot-scan-Codex.md) · [Code, commands, data and hashes](https://github.com/jjoshua2/verifier/tree/31c14041731815f7d79a9d093c18a636c790165b/experiments/vector_width) · [Build hashes and tests](../audit/spin-634-pivot-scan/width-checks.json)

One AMD EPYC 9V74 host, GCC 14.2, FP64. Only the guide was targeted at x86-64-v3.
The signed host library stayed native in both arms. The comparison is against the first commit of #34.
The two changes are in the same PR to keep the portability fix with the original optimization.

| Attempt | Observation | Decision |
|---|---|---|
| Development, seed 3031196 | Four mixed batches and one dense batch of 32 matched on endpoints and metadata | Freeze the four-lane choice on AVX2 without AVX-512F |
| Held out, seed 3037196, 1 CPU | 16 of 16 paired batches faster. Median proposal CPU 10.82× faster. All 408,856 decisions matched including 38 complete replays | Passed the timing threshold. The paired interval uses 10,000 resamples |
| Signed state, seed 3039196, affinity 3 only | One matched pair of timings then no progress. Stopped the probe | Excluded |
| Same seed, affinity 7 only | Stopped during initialization. A stack sample showed a JAX callback converting the input to NumPy and the caller waiting on a result | Excluded. Same symptom as the [earlier single-CPU issue](2026-12-29-X-spin-634-lazy-guide-Codex.md) |
| Same seed, affinity 5,6,7, one OpenMP thread | Four corrected steps across 256 × 16 replicas. Proposal CPU 338.53 to 31.17 s. Total wall 376.61 to 49.13 s. 234 replays, worst checked error below 1e-8. Both streams and all states matched at every step | 7.67× elapsed speedup on this short probe |
| Rollup under the AVX2 target | 25 passed including 108-site, independent NumPy determinant, singular last panel, exact sector and hybrid checks. Two deprecation warnings | Passed |
| Native build, AVX-512 | Same shared-library and text-section SHA-256 before and after width selection | No native code change on this toolchain |

Do not combine these percentages with the AVX-512 results. A physical Ryzen workstation, the entry's own AVX2 code,
ordinary burn, production, score quality and mixing were not measured here. Never retarget a running job.
