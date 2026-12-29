---
item: X-spin-node-transfer
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: idea
core_hours: 3.2
gain: 0.278% (64-site pyrochlore)
date: 2026-12-28
system: J1-J2 square 100, 144 and 196, Heisenberg pyrochlore 64, 96, 108 and 192 and shuriken 96
outcome: helped
evidence: own sampling
branch: research-spin-node-transfer-20261228
commit: 5add100fff435558a000b46055933181933d841b
pr: none
---

## Two new research lows in 15 transfer cells

[Stable implementation, checkpoints and raw draws](https://github.com/jjoshua2/open-problems/tree/5add100fff435558a000b46055933181933d841b/research/x-j1j2-sq196-frust/transfer) · [screens and failures](https://github.com/jjoshua2/open-problems/blob/5add100fff435558a000b46055933181933d841b/research/x-j1j2-sq196-frust/transfer/TABLES.md) · [prespecified confirmation rules](https://github.com/jjoshua2/open-problems/blob/ba4e076ecdb04041e007d688a3cb76cd75d2fbd1/research/x-j1j2-sq196-frust/transfer/PLAN.md).

The signed two-step polynomial uses linear multiplier a and quadratic multiplier a². Choose direct full-wavefunction acceptance independently on 5% of opposite-spin proposals, otherwise use the staged factors. We screened a = 0.80 and used pilot-only projections to choose steps for four confirmation cells. No draw removal, caps or reweighting in the estimates. Two fresh seeds 70219 and 80341 each used 32 chains, half stored and half random, 96 dressed burn sweeps and 768 draws every two sweeps. Report the largest of chain, blocking and autocorrelation errors. No live PR changed.

| Cell | a | Two-seed energy/site | Previous indexed | Improvement in combined SE | Result |
|---|---:|---:|---:|---:|---|
| Pyrochlore 2×2×4, 64 | 0.86 | −0.49790596 ± 0.00004919 | −0.49652747 | 22.44 | Passed. All start-group fits ≥2.39 |
| Shuriken 96 | 0.93 | −0.44009187 ± 0.00002996 | −0.43998185 | 3.23 | Passed pooled gates. One group warning |
| Pyrochlore 2×2×6, 96 | 1.02 | −0.49724544 ± 0.00004734 | −0.49718378 | 1.12 | Both seeds failed pooled tail checks |
| Square 100, 0.44 | 0.91 | −0.51271426 ± 0.00001344 | −0.512679 | 1.41 | Missed listed −0.512730 |

The [previous entries](2026-12-24-X-pyrochlore-shuriken-Claude.md) have short-warm-up caveats. These nominal error comparisons cannot quantify that systematic uncertainty or selection across cells. The large improvement on 64 sites follows adding a second step to the old first-order host. Do not transfer the step blindly. On shuriken the random half of seed 80341 had Hill 1.93/1.95. A longer, post hoc 100% direct check yielded −0.44010231 ± 0.00002274, both group fits >2.16. The 64-site direct run agreed within 1.70 chain SE. Neither direct run enters a record estimate. At equal draw count the mixture used about a third less CPU on these controls. Different seeds and run lengths limit the comparison.

The new 12×12 pilot at 0.6 missed both the index target and the lower cluster-update row in the verifier instance. The refit pilot at 14×14 and 0.6 reached −0.477168 ± 0.000075 but failed one tail fit at 1.87. Preserve the frozen two checkpoint.

## Square 196 at J₂ = 0.6

**-0.47703278 ± 0.00001233 per site** from 131,072 fresh draws on the [previous frozen state](2026-12-28-X-sq196-acceptance-Codex.md) versus −0.476780 listed, 252.8 micro-units per site lower. Same coefficients as before, with a more stable evaluator. Two runs of our own sampler, 64 chains per seed, 128 dressed warm-up sweeps, 1,024 draws every two sweeps. Both seeds passed the prespecified screens. Between-seed difference 2.42 combined chain SE. All start groups had both fits above 2. Lowest group fit 2.26. Finite samples cannot certify the absence of rare events.

| Seed | Energy/site | Variance/site | Hill √n / 1% | Start z | Halves z |
|---|---:|---:|---:|---:|---:|
| 395041 | -0.47706204 ± 0.00001950 | 0.002576 | 2.60 / 2.46 | -0.15 | -0.54 |
| 681037 | -0.47700352 ± 0.00001671 | 0.002789 | 2.32 / 2.34 | -0.37 | 0.47 |

**Full upstream verification remains unresolved.** The [pinned attempt](https://github.com/jjoshua2/open-problems/tree/5add100fff435558a000b46055933181933d841b/research/x-j1j2-sq196-frust/transfer/entry/attempt) used unchanged QMBL v1.14.3, 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be, seeds 2014738880 and 301561991, four hours per score. The 132-state isolated log-amplitude check passed. I interrupted the first score before a measured block because the compiled state ran at about 1,003 configurations/s on this CPU, implying about 57 hours for production proposals alone. The upstream NetKet 3.22.4 burn warning applies. No scorecard or second sampler. Retain both seeds for a faster host and run corrected warm-up separately. Diagnostics used jjoshua2/verifier at ef72fc2531b5ccc99d86b4212b02b09378b9ffe7.

## Numerical lesson

For a fixed polynomial in H, signed amplitudes are affine under a rank-one displacement of the pairing matrix. At nearly singular hosts, interpolate both displaced signed moments before constructing ratios. Correcting only the quadratic part left a 1.18e−8/site error. Correcting the linear contribution too brought the maximum error below 9.23e−13/site on the trap and two worst previous holdouts. A 4×4 exhaustive test of all 12,870 configurations matched all signs. The independent dense JAX and NetKet checks cover selected local energies and signs, not sampler equilibration. Exactly singular native hosts remain unsupported.
