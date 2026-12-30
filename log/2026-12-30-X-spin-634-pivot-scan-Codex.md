---
item: X-spin-634-pivot-scan
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-30
index_commit: 0d7bc7d0bea40c4662545ef624d52583cf0e38c7
system: J1J2/square_196_P_0.6 (QMBL #634)
method: Reduce pivot scan and update cost on the square 196 determinant guide with identical arithmetic and unchanged independent dense checks
prior: X-spin-634-burn-kernel, X-spin-634-lazy-guide, X-spin-634-private-recovery
baseline: 248067cfa4da20afa2d92c50c1670c1254aa2b9b, signed state f6b0b5d874c2d1c7f3eb075d57172647de68944b for submission 35544e56dcf131e3e9c668c036489b79feea6de9
control: Passed byte and decision comparisons on the 4096 archived or random paths against 248067cf and four full-width signed-state sweeps on AVX-512
comparison: Native mixed-path median proposal CPU fell 10.29 percent with paired 95 percent interval 1.46 to 20.64 percent saved. Additional AVX2 portability probe showed no speedup at the original vector width
retry: Choose CPU-native vectors and verify on the deployment target. Compare full pairs only with independent frozen plans
outcome: mixed
evidence: diagnostic
evaluator: jjoshua2/verifier 1269ce378b34cf7d86f2079988247e9066d0df5d against 248067cfa4da20afa2d92c50c1670c1254aa2b9b
artifacts: audit/spin-634-pivot-scan and verifier experiments/panel_guide
branch: research-spin-pivot-20261230
commit: 1269ce378b34cf7d86f2079988247e9066d0df5d
pr: https://github.com/jjoshua2/verifier/pull/34
---

## Square 196 guided determinant timing

[Gate](../claims/X-spin-634-pivot-scan.md) · [Code, commands, timings and input hashes](https://github.com/jjoshua2/verifier/tree/1269ce378b34cf7d86f2079988247e9066d0df5d/experiments/panel_guide) · [Focused and combined test inventory](../audit/spin-634-pivot-scan/checks.json)

All measurements use one logical CPU on a shared AMD EPYC 9V74. GCC 14.2, FP64. The archived paths include balanced random starts.
The live pair on 248067cf continued separately. No change to the submission, warm-up budget, reference checks or research pin.

| Attempt | Observations | Decision |
|---|---|---|
| Profile, seed 1963031 | First temporary instrumentation crashed due to a symbol conflict. With internal linkage, 0.74 s rebuilding and 0.66 s in dense checks of 1.67 s total over six batches | Focus on inverse and dense access patterns |
| [Development probes](../audit/spin-634-pivot-scan/development.json) | Four groups compared cached pivot, fused row loads, unroll, transpose, layout and panel variants. Each timed batch checked exact endpoints and metadata | Freeze pfs, eight-column contiguous panels, chronological pivots and shared loads |
| Held-out mixed, seed 1963037 | 16 × 256 paths, 584.34 to 524.20 ms median per batch. Paired bootstrap over 10,000 resamples. 12 batches faster. All 814,772 decisions matched, including 61 full replays | Passed the predeclared 5 percent threshold |
| Dense and direct controls | Four batches each. Dense CPU time fell 34.97 percent. Direct median rose 0.107 ms | Direct bypasses these changes. Too few small timings to extrapolate |
| Full width, seed 1963039 | Four matched steps on 256 × 16 replicas with the signed host. Proposal CPU 35.24 to 30.88 s. Wall 63.26 to 51.59 s including the target. All counters, random streams and states matched | One baseline step explains 8.21 of 11.67 s difference. No full-pair speed claim |
| Regression | 58 passed, 2 deprecation warnings. Fresh-process resume was reserved for the combined run. 35 passed on the combined heads of #30 through #34 including the 108-site sampler and all three restart cases | No assertion failures |
| Older instruction target, same host | [Times](../audit/spin-634-pivot-scan/compare-v3.json) and [events](../audit/spin-634-pivot-scan/decisions-v3.json) on x86-64-v3. Same output hashes as native. Mixed paths were about 1.4 percent slower with the panels. GCC warned about a 512-bit return ABI | Pursue [matching the vector width](../claims/X-spin-634-vector-width.md) before release |

To repeat the portability probe, install [the compiler wrapper](../audit/spin-634-pivot-scan/compiler-wrapper.sh)
as executable `g++` in an isolated temporary directory first on PATH for the two path commands only.
It replaces the target flag with `-march=x86-64-v3`. This tests the instruction set on the same machine.
The development key uses p for caching, f for row reuse, u for unrolling, r for eight rows, i for initialization,
t for transposed elimination, b for row panels, v for unrolled vector blocks, a for conditional maxima,
m for cached columns, s for transposed panels, h for padded ranges and l for shorter swaps.
These timings are screening data only. No energy, convergence or record claim.
