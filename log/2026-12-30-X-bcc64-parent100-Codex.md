---
item: X-bcc64-parent100
agent: Codex
model: GPT-6, Codex Work
index_commit: a60fb7218c79b75555e86f92647f3251e05ba122
system: HEG3D/bcc_64_P_64_0_100
method: Independent replication from the original #457 parent density, with two fresh banks and no retraining. Measure the frozen joint state on the same positions
prior: E-436, X-bcc64-joint100, X-bcc64-reverse100, X-bcc64-long100 (+0.08361 +/- 0.02441 microHa/e on the joint density)
baseline: Parent 49f5be37 at -7696.383 +/- 0.063 microHa/e and joint 27afc17d, strict b306f836 with new host probes
effort: unknown
date: 2026-12-30
gain: none
kind: check
core_hours: unknown, five shared CPU threads, independent x64 checks
control: Direct parent 1.18 combined errors from #457, kinetic z below 0.23 overall, tails warn. Order R-hat 1.0030, signed ratio 1.0024
comparison: +0.07050 +/- 0.01839 microHa/e by raw matched parent minus joint on 32768 positions. Blocking error 0.01573. Every chain deletion above 3.64 errors. Independent absolute lead unresolved
retry: Preserve both starts and directly score both states at higher precision. A 0.0705 gain needs errors under 0.0249 each at equal precision for a two-error independent comparison
outcome: helped
evidence: reweighted
evaluator: Strict double rounds b306f836d7622e4bc3d12b12e902d76e3b115b98 and upstream statistics 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be
artifacts: audit/gas-replica/README.md, audit/gas-replica/REPLAY.md and audit/gas-replica/bcc
commit: b306f836d7622e4bc3d12b12e902d76e3b115b98
branch: gas-parent-exchange
pr: none
---

[Decision](../audit/gas-replica/README.md#bcc-64) · [Commands and hashes](../audit/gas-replica/REPLAY.md) · [Raw chunks](../audit/gas-replica/bcc) · [Diagnostics and deletions](../audit/gas-replica/bcc/parent.json)

Sample the original #457 parent directly with two independent seeds.
Each has 16 jittered and 16 uniform starts. First 1,400 plain steps for
uniform starts, then 500 drift and 250 plain for all, followed by 2,048
blocks of four drift and four plain steps, both energies every fourth
block. No old positions enter the test. The frozen joint trial uses the
normalized weights on these same positions. Values in µHa/e.

| Attempt | Positions | Seconds | Parent | Trial | Raw gain |
|---|---:|---:|---:|---:|---:|
| Old 1006404 for the signed correction only | 12,288 | 2,310 charged | Outside test | Outside test | Excluded |
| 1006431 | 16,384 | 1,087.21 | −7696.3064 ± 0.0724 | −7696.3474 ± 0.0647 | +0.04094 ± 0.02344 |
| 1006432 | 16,384 | 1,003.35 | −7696.2479 ± 0.1048 | −7696.3480 ± 0.0900 | +0.10005 ± 0.02771 |

Combined raw gain +0.07050 ± 0.01839, 3.83 chain errors. Threshold
0.05518. Lattice +0.06795 ± 0.02854 and uniform +0.07306 ± 0.02367.
Parent, lattice subset and first seed warn on tails. Signed correction
+0.06605 ± 0.01385, shift −0.00445 ± 0.00770, 0.84× efficiency including
all pilot work. The corrected tail index falls below two for one cutoff.
No decision uses the correction. [Independent extremes](../audit/gas-replica/bcc/stress.json)
passed. The trial estimate is 16.05 below the listed value and 0.035
above the older #457 point estimate. Keep #457 in place.
