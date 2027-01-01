---
item: X-heg-strong33
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: 7.93
gain: none
date: 2027-01-01
index_commit: 24d9f2e4005c4c2567c390a873a515819986d019
system: HEG2D polarized triangular research torus N128 rs33 twists 10 and 11
method: Triple the gradient guide weight and shorten the HMC trajectory at frozen Shape, twice the retained length, retest C11 price drift and kinetic balance
prior: Q-06, X-heg-shape33, X-heg-response33, X-heg-long33, X-heg-three128
baseline: 05ecf7c7b858751c777d5cd610466705bbd211f9. Shape gap +.406 ± .190, C11 gainPrice early minus late +.05620 ± .01368 (512 block .02421) and pooled C balance +7.55 ± 2.87 µHa/e.
control: All 12 signed maximum-influence checks passed. Largest anchor discrepancy under 4e-14. C11 B time −.43 ± 4.70 and fresh C balance −1.73 ± 2.37. G10 price time flagged. Compact command initially missed grid on the module path, fixed and reran.
comparison: Fresh G −29220.933 ± .131 C −29221.398 ± .151 gap +.465 ± .200. Combined gap +.435 ± .138 maximum block error .125. C11 gainPrice time +.04493 ± .02461 fresh. Combined +.05056 ± .01408 with .01730 block error.
retry: Change guide and trajectory separately, estimate quarters in C11 and test the size response at 64.
outcome: mixed
evidence: own sampling
evaluator: Native strong guide a09dea0acf69fbffb19b88c332790b1a66eb4e20. Research-stable bcf4ff03 and upstream 83528b6f checked. No QMBL row.
artifacts: https://github.com/jjoshua2/open-problems/blob/ca7bade0200810ac3be072fa60d91bef381dbb7e/research/heg-periodic-fields/pulse33/README.md
branch: codex/heg-dilation33
commit: ca7bade0200810ac3be072fa60d91bef381dbb7e
pr: none
---

[Sampling, limits and commands](https://github.com/jjoshua2/open-problems/blob/ca7bade0200810ac3be072fa60d91bef381dbb7e/research/heg-periodic-fields/pulse33/README.md) · [Registered decisions](https://github.com/jjoshua2/open-problems/blob/ca7bade0200810ac3be072fa60d91bef381dbb7e/research/heg-periodic-fields/pulse33/plan.md) · [Compact contrasts](https://github.com/jjoshua2/open-problems/blob/ca7bade0200810ac3be072fa60d91bef381dbb7e/research/heg-periodic-fields/pulse33/pulse.json) · [Controls](https://github.com/jjoshua2/open-problems/blob/ca7bade0200810ac3be072fa60d91bef381dbb7e/research/heg-periodic-fields/pulse33/stencils.json) · [Method](../library/code/strong-gradient-guide.md)

| Attempt | Direct µHa/e | Finding |
|---|---:|---|
| [G10](https://github.com/jjoshua2/open-problems/blob/ca7bade0200810ac3be072fa60d91bef381dbb7e/research/heg-periodic-fields/pulse33/fresh/G10.json) | −29221.074 ± .116 | Price time +.06664 ± .01668, block .02387 |
| [G11](https://github.com/jjoshua2/open-problems/blob/ca7bade0200810ac3be072fa60d91bef381dbb7e/research/heg-periodic-fields/pulse33/fresh/G11.json) | −29220.793 ± .234 | No threshold flags |
| [C10](https://github.com/jjoshua2/open-problems/blob/ca7bade0200810ac3be072fa60d91bef381dbb7e/research/heg-periodic-fields/pulse33/fresh/C10.json) | −29221.342 ± .174 | Price time −.06528 ± .02554 |
| [C11](https://github.com/jjoshua2/open-problems/blob/ca7bade0200810ac3be072fa60d91bef381dbb7e/research/heg-periodic-fields/pulse33/fresh/C11.json) | −29221.454 ± .248 | B +1.25 ± 3.59. Earlier time warning did not meet repeat threshold |
| Combined | G −29221.052 ± .091 C −29221.487 ± .103 | Gap 10 +.086 ± .158, 11 +.785 ± .226. Strong sensitivity to twist. No phase claim |

New raw paired gains over Response .1404 ± .0141 G and .1442 ± .0185 C. Over 524288 new observations. Same coefficients as the prior study. Every independent energy comparison allowed the registered combination.
