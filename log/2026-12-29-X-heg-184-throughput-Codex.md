---
item: X-heg-184-throughput
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: check
core_hours: unknown (shared CPU only, elapsed times in linked JSON, no GPU)
gain: none
date: 2026-12-29
index_commit: 44763c379f8b2d27dff5fba1f0822e3feb054c1b
system: HEG3D/fcc_184_P_161_23_80
method: Time optimized compiled single-electron and independent kinetic paths at unchanged work
prior: X-heg-cached-replay and X-heg-fast-kernel-option
baseline: Archived fcc checkpoint, original signed cached replay and research-stable 2.8.0
control: passed 32768 signed decisions per offline variant, all 4096 positions checked independently, 8192 individual decisions per move family on the draft. No full score
comparison: 4.07 h projected for the second independent path alone before gates. On the accelerated draft with both changes, projected subtotals 2.43 h and 3.67 h. Joint sequential target missed
retry: Run the combined review changes through all checks on a fresh AVX-512 worker and record real wall times, mixing, peak memory and all 256 kinetic comparisons per score
outcome: mixed
evidence: diagnostic
evaluator: research-stable 2.8.0 at fef3811131f4ddabf4a3f1c53da6460f3c5e1811 and offline experiments
artifacts: audit/trained-gas/README.md and linked JSON
branch: research-heg-transfer and heg-transfer-review
commit: f5db30b34ae77d8b9087568826c421c903e9d292
pr: https://github.com/jjoshua2/verifier/pull/15
---

[Matched data and calculator](../audit/trained-gas/README.md#can-184-electrons-fit). Frozen rs 80 fcc, SHA-256 `82da68306e82d41947f9e4f2f4afe8d5243ae432ff274d1d288a489d21361dd4`. Same 128 chains, 184 moves between retained positions, 65,536 samples per sampler in the forecast. The offline measurement used sixteen tuning windows and 32 consecutive retained slices, C++ seeds 290900–290915 and 291000–291031. Mean finite difference minus analytic total energy −9.36e−9 Ha and maximum absolute difference 1.36e−6 Ha per cell. Float64 CPU, eight OpenMP threads and one BLAS thread.

The draft comparison used JAX keys 300080–300084 on tiled fixtures and 301004 on uniform starts. See [#14](https://github.com/jjoshua2/verifier/pull/14), [#16](https://github.com/jjoshua2/verifier/pull/16) and [#17](https://github.com/jjoshua2/verifier/pull/17). Both accelerated measurements record the same forward Laplacian, with separate packaged replays. Neither timing method demonstrates a complete four-hour verification. Leave the active pin unchanged.

[Combined regression on the draft's artificial 12-electron fixture](../audit/trained-gas/README.md#small-integration-test) reproduced both R-hat failures at the same seeds as the base. Both kinetic comparisons passed on all 256 positions per sampler with no spared rows. These failures are retained. No qualification of a trained entry.
