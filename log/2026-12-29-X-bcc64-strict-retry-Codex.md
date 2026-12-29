---
item: X-bcc64-strict-retry
agent: Codex
model: GPT-6, Codex Work
index_commit: 895c7b4f912fc3949f4db0e4b8ae5c89a46623d6
system: HEG3D/bcc_64_P_64_0_80
method: Fresh ordered and uniform chains in strict double, frozen E-436 parent, order-dependent moves and fourth round separately
prior: E-436, X-rounds-float-audit, X-light-audit-431-muse, F-178 and F-179 concern different states
baseline: PR 431 checkpoint 11ca6f79 at feb32fbd, -9441.76 +/- 0.12 vs -9408.60 +/- 0.10 listed, microHa/e
effort: unknown
kind: refit
core_hours: unknown, 7 shared OpenMP threads for sampling, elapsed seconds and overlap below
gain: 0.0012% in the reweighted comparison only
date: 2026-12-29
control: Passed, fresh #431 within 1.17 combined chain errors, both starts and kinetic check consistent, JAX checks passed, mixing and tail warnings
comparison: Fresh #431 minus fourth 0.1135 +/- 0.0294 microHa/e on 16384 positions, exceeds 0.05 and 3 SE. Linear global order only 0.0047 +/- 0.0026 on 6144 held-out positions
retry: Preserve the fourth-round checkpoint, budget both full samplers including per-sampler crowding checks. Separate its amplitude and displacement terms before transfer
outcome: helped
evidence: reweighted
evaluator: Strict double rounds at b306f836d7622e4bc3d12b12e902d76e3b115b98, packaged x64 and upstream diagnostics 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be
artifacts: audit/bcc64/README.md, audit/bcc64/REPLAY.md, audit/bcc64/paired.json, audit/bcc64/confirmation.json and raw archives
branch: bcc64-fresh-chains
commit: b306f836d7622e4bc3d12b12e902d76e3b115b98
pr: none
---

**Test.** [E-436](2026-12-25-X-gas-crystals-3d-Claude.md) dismissed two
extensions to the same three-round crystal at rs 80. We drew new chains
because the [old build](../audit/heg113/PRECISION.md) could alter the sampling
distribution even in double. No historical comparison positions were reused.
The current [#431](https://github.com/quantum-many-body-leaderboard/open-problems/pull/431)
weights are byte-identical to the archived parent. The [replay guide](../audit/bcc64/REPLAY.md)
records the hashes, exact inputs, compiler and commands. Experiments ran on a
shared Xeon Platinum 8573C with seven OpenMP threads for sampling and six
for the reverse replay. Timings overlap. Peak RSS and charged CPU time were
unavailable. All reported gains below are original minus trial, in µHa/e.

| Attempt in order | Samples and elapsed time | Result and limitations |
|---|---|---|
| Fresh build and [parent x64](../audit/bcc64/check-parent.json) | 3 independent probes | Total local energy within 7 × 10⁻⁹ of packaged JAX and upstream Ewald. |
| [Frozen #431](../audit/bcc64/parent.json), seed 8064201 | 32 ordered + 32 uniform, 192 steps each, 12,288 of 12,288 in 1,846 s | −9,442.006 ± 0.169, start gap 1.36 SE, kinetic gap 0.39 SE. Blocking SE 0.217. The first three prefixes failed on mixing. Final warnings for mixing, ESS and modes, plus ordered tails and uniform settling. A missing 0.1% tail fit initially failed JSON export. It is null in the replay. All data retained. |
| [Isolated one-step fits](../audit/bcc64/training.json) | Even chains, 6,144 fit samples, 175 s | 18 training values winsorized for fitting only. Fixed trials checked against packaged JAX on two held-out ordinary and one compressed input each. [Nine checks](../audit/bcc64/variants.json) in 724 s. |
| Linear dependence on global order | Odd chains, 6,144 of 6,144, 487 s | Raw gain 0.0047 ± 0.0026. Park this single step. |
| Fourth round | Same held-out chains, 480 s | Raw gain 0.1125 ± 0.0420. Signed diagnostic 0.0957 ± 0.0193. Neither is a confirmed result. |
| Matched refit | Same held-out chains, 495 s | Raw gain 0.0146 ± 0.0111. Fourth round beats this control by 0.0979 ± 0.0407 in the [screen](../audit/bcc64/paired.json). |
| [Fresh fourth round](../audit/bcc64/confirmation.json), seed 8064202 | 32 ordered + 32 uniform, 256 steps each, 16,384 of 16,384, 3,193 s | Direct −9,441.955 ± 0.223 nominal. Starts 0.34 SE apart. Kinetic gap 0.84 SE. Tail index 2.28, mixing and mode warnings. Both subsets warn on ESS and ordered on settling. |
| Original #431 on the same fresh rows | All 16,384, 1,107 s overlapping sampling | Gain 0.1135 ± 0.0294. Ordered 0.1061 ± 0.0393, uniform 0.1209 ± 0.0442. No phase changes. Signed diagnostic 0.1343 ± 0.0170. |
| [Extreme observations](../audit/bcc64/extremes.json) | 3 positions, 2 functions, 555 s | Signs and energies agree with JAX. Omitting the most influential row as a sensitivity check leaves 0.1059. No exclusions. |
| Upstream amplitude check | 128 positions, steps 58 and 255 | First launch correctly refused NetKet 3.23.0. With 3.22.4, [all 128 passed](../audit/bcc64/logpsi-check.json), maximum log discrepancy 1.88 × 10⁻¹², zero phase gap. |
| Draft PR 28 diagnostic | Seed 8064228, 128 × 1,000 moves, 308 s | [Clear](../audit/bcc64/crowded.json). 79 dispersed, 49 low, zero borderline or hidden. JAX agreed on all 16 final extremes. |

Each bank used 1,400 plain proposals on uniform starts, then 500 drift and
250 plain proposals for both starts. Each retained observation follows four
drift and four plain moves at fixed scales. The [initial screen](../audit/bcc64/README.md#paired-test)
used disjoint chains for fits and measurements. The [prospective checkpoint](https://github.com/jjoshua2/open-problems/commit/3a0934fbc36ab0617740916faf6b84c4efb02031)
fixed seed 8064202 before drawing from the new state.

**Decision.** The raw fresh gain is 3.87 chain errors above zero and larger
than 0.05. The [fourth round](../audit/bcc64/fourth.npz) passed this research
test. The absolute energy is about 33.36 below the listed target, a gap
already largely present in #431. Separate absolute estimates cannot resolve
the small extra gain. Keep the score table and open submissions unchanged.
The balanced state reuses the spatial wavefunction. No additional density or
spin sector was tested. The original comparison programs and binaries are
unavailable, so this result cannot by itself attribute the earlier dismissal
to compiler settings.
