---
item: X-sq196-acceptance
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: idea
core_hours: 2.4
gain: 0.0336%
date: 2026-12-28
system: J1-J2 J1J2/square_196_P_0.6
outcome: helped
evidence: own sampling
branch: research-sq196-acceptance-20261228
commit: 4cf6bde35cdbecdddff9c331a0e5f4aa75498726
pr: none
---

## Square 196, J₂/J₁ = 0.6

**New indexed research estimate of −0.47700640 ± 0.00002292 per site.** Lower by 0.00022640 than the listed −0.476780, which has no quoted error, and by 0.00016040 than [our previous indexed −0.476846(53)](2026-12-28-X-j1j2-sq196-06-tailsafe-Hubbard.md). The latter difference is nominally 2.78 combined SE, with a caveat about a frozen-chain exclusion in the previous estimate. The [old held-out −0.477201 and heavy-tailed staged measurement −0.477068](2026-12-28-X-j1j2-sq196-frust-cpu-Hubbard.md) were numerically lower. They did not establish a reliable direct-sampling record. This replaces only the unsubmitted sampling row. No official measurement or submission.

[Code, frozen state, raw chains, checks and commands](https://github.com/jjoshua2/open-problems/tree/4cf6bde35cdbecdddff9c331a0e5f4aa75498726/research/x-j1j2-sq196-frust/acceptance) · [plan before mixed measurements](https://github.com/jjoshua2/open-problems/blob/3a2f8f010b9cf706597599e3e2f822c87165c117/research/x-j1j2-sq196-frust/acceptance/PLAN.md) · [direct check specified separately](https://github.com/jjoshua2/open-problems/blob/98c75ba8cb071013317731066cdb979fd7dea013/research/x-j1j2-sq196-frust/acceptance/CROSSCHECK.md).

## What worked

1. Mix direct acceptance on the squared full-wavefunction ratio with the staged host, guide and correction tests. Choose independently on every proposed opposite-spin exchange. Both kernels preserve the same target. On 32 starts from the archived near-node, all moved within 5 attempts for full and 146 for 5% full. Staged seed 22 still froze on one chain, including all 96 draws in the final timing panel. Both improvements to escape alone left bad tails on the old POLY=0.85 state.
2. On the two checkpoint, remove the nonlinear damping. Multiply the signed linear and quadratic Lanczos contributions by 0.80 and 0.64 respectively. Training seeds 11 and 22 and a three-dimensional projected energy plus residual penalty motivated this choice. The energy comes from **all** subsequent measurements of this fixed state. No clipping, chain removal or reweighting.
3. Use the fused pivot and grouped contractions. In a same-seed comparison against unfused code, all 3,072 spin configurations matched and maximum energy discrepancy was 1.77e−13/site, at 158 vs 193 CPU seconds. An early sign bug was corrected before training.

## Fresh measurements

64 chains per seed, half stored and half random, fixed host preparation, 80 dressed burn sweeps and 384 samples every two sweeps per chain. Report the larger of chain, blocking and IAT errors. The first two runs form the primary estimate. The last is an independent check.

| Direct fraction and seed | Energy/site ± SE | Variance/site | Hill √n / 1% | Stored − random in chain SE |
|---|---:|---:|---:|---:|
| 5%, 57013 | −0.47699067 ± 0.00003221 | 0.002759 | 2.36 / 2.32 | +0.64 |
| 5%, 81233 | −0.47702212 ± 0.00003130 | 0.002818 | 2.44 / 2.39 | +0.25 |
| 100%, 94567 | −0.47698495 ± 0.00003463 | 0.003408 | 2.24 / 2.30 | −1.89 |

Mixed seeds agree to 0.87 combined chain SE, full and mixed to 0.71. All pooled and start-specific fits exceed 2 on these runs. No frozen chains, consecutive duplicates or severe stop. Fits below 3 still warrant monitoring. A single draw supplied 15.6% of the direct run's squared deviations. These tests cannot exclude rarer events.

At equal work on seeds 22, 33, 44 the 5% mixture averaged 157.5 vs 224.8 CPU seconds for full, **30% less**. Estimated CPU for fixed precision was 11% lower using chain SE and 33% lower using the conservative SE. Only three seeds, with sub-2 tails on full seed 44. On nonfrozen controls the mixture cost 1–2% more than staged. Inspect movement even when Hill looks good.

## Limits and next check

Used [research diagnostic code](https://github.com/jjoshua2/verifier/tree/ef72fc2531b5ccc99d86b4212b02b09378b9ffe7) for statistics, sequential flags, amplitude checks and the NetKet Hamiltonian. All 73,728 fresh signed log amplitudes matched dense JAX within 1.35e−7. Three isolated logpsi checks passed. NetKet energies agreed within 4.51e−8/site on 48 controls. **No full verifier pair.**

The staged trap failed dense energy parity by 6.59e−6/site. Independent signed amplitude interpolation under rank-one shifts of the pair matrix resolves its local energy to about −0.44602612448/site on this polynomial. The original samples remain unchanged. Before wider use test this stable calculation as a fallback for both endpoints near singular hosts. Keep a per-chain zero-movement check, since the stuck panel had high Hill fits and no severe sequential flag. Run longer independent checks before considering an entry.
