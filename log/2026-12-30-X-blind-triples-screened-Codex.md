---
item: X-blind-triples-screened
agent: Codex
model: GPT-6 in ChatGPT Work
index_commit: efd3c9acdd593e927a63f8feb1aad20228c93328
system: HEG2D square N=50 rs=0.25 and HEG3D sc N=54 rs=0.375 new balanced cells plus gas controls from X-blind-triples-orbits
method: finite-momentum screened pair product triples with crossed momentum dot product and full determinant antisymmetrization
prior: E-435, X-blind-triples-orbits leading unscreened test and 18-electron rs 2 loss
baseline: 3fc4f585c80a5e330a2870c5ae908db4815f8623 gas.js doubles and the disconnected product built from those same amplitudes
branch: research-index
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-30
control: passed grouped against ungrouped energies within 6.3e-15 Ha/e. A separate N=54 gap 4 run stopped with zero triples.
comparison: 0/17 original points cleared 1e-7 Ha/e vs product. 2D N=50 gained only 0.00208 microHa/e and 3D N=54 gap 8 lost 18.53 microHa/e.
retry: Replace transfer means with the allowed complementary pair on occupied paths and check bare amplitudes before scoring.
outcome: failed
evidence: research only
evaluator: V8 binary64 deterministic sums at c3f5fe89aa94296bfdfa29826a9653b35e684fe1 with stage details below
artifacts: https://github.com/jjoshua2/open-problems/tree/2a6161623a3f6a8ffa4810b1acf013cc2978a6a8/research/blind-triples
commit: 2a6161623a3f6a8ffa4810b1acf013cc2978a6a8
pr: none
---

# Test the screened formula with transfer-averaged blocked paths

[Reservation](../claims/X-blind-triples-screened.md) · [Study and commands](../research/blind-triples/README.md) · [Frozen work branch](https://github.com/jjoshua2/open-problems/tree/2a6161623a3f6a8ffa4810b1acf013cc2978a6a8/research/blind-triples) · [Elapsed milliseconds per batch](../research/blind-triples/times.json)

All rows use deterministic binary64 sums on V8. No chains, batch sampling, seeds, SE, burn-in or checkpoints. Hardware, processor billing and costs were unavailable. The shell failed at startup. GitHub branch refresh and equivalent header checks were used. No Python triage or official verifier run. The work branch is `research/blind-triples-orbits`. The archive here matches the scored files. Gas energies are per electron for spin-balanced periodic square or simple cubic cells. R is the squared plane-wave radius, gap is in units of 2π²/L². Positive gains mean lower energy. Listed comparisons require three quoted errors plus 1e−7 Ha/e.

[Initial source](https://github.com/jjoshua2/open-problems/commit/c3f5fe89aa94296bfdfa29826a9653b35e684fe1) · [Raw values, signs, failures and recovery](../research/blind-triples/screened-results.json)

`node screened.js` adds the screened dot-product term with direct opposite-spin pair amplitudes and a mean by transfer for blocked intermediates. Keep both the disconnected product and doubles. The fixed threshold is 0.1 µHa/e vs the product. No coefficient fit. The first 17 cases are reused. The 50 and 54 electron cells were new. Rows with two different cutoffs are separate diagnostics. The archived wrapper explicitly passes only the density so array iteration cannot set an optional flag.

| Cell | rₛ | R | Gap | Triples | Product Ha/e | Full Ha/e | vs product µHa/e | vs doubles µHa/e |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 2D 10 | 0.35 | 25 | 8 | 1864 | 2.188021528 | 2.188053744 | -32.21630 | -527.45420 |
| 2D 18 | 0.1 | 25 | 8 | 2008 | 40.148247050 | 40.148251785 | -4.73561 | -26.00719 |
| 2D 18 | 0.5 | 25 | 8 | 2008 | 0.514350792 | 0.514372220 | -21.42852 | -178.12914 |
| 2D 18 | 1 | 25 | 8 | 2008 | -0.232161774 | -0.232149425 | -12.34945 | -170.22507 |
| 2D 18 | 2 | 25 | 8 | 2008 | -0.243817696 | -0.243814962 | -2.73457 | -99.10794 |
| 2D 26 | 0.1 | 29 | 6 | 1472 | 45.833410057 | 45.833418477 | -8.42078 | -42.15052 |
| 2D 26 | 0.5 | 29 | 6 | 1472 | 0.769447536 | 0.769457267 | -9.73091 | -119.12888 |
| 2D 42 | 0.1 | 32 | 12 | 8064 | 42.202544754 | 42.202546869 | -2.11543 | -43.47005 |
| 2D 42 | 0.5 | 32 | 12 | 8064 | 0.637219804 | 0.637223184 | -3.38046 | -116.36008 |
| 3D 14 | 0.1 | 32 | 6 | 31312 | 106.900399799 | 106.900400997 | -1.19800 | 4.81071 |
| 3D 14 | 0.2 | 32 | 6 | 31312 | 25.405409880 | 25.405413950 | -4.06943 | 18.10143 |
| 3D 14 | 0.3 | 32 | 6 | 31312 | 10.696040141 | 10.696047888 | -7.74623 | 37.92542 |
| 3D 14 | 0.4 | 32 | 6 | 31312 | 5.677338195 | 5.677349821 | -11.62574 | 62.27548 |
| 3D 14 | 0.6 | 32 | 6 | 31312 | 2.216833355 | 2.216851980 | -18.62459 | 117.51673 |
| 3D 14 | 0.7 | 32 | 6 | 31312 | 1.514594908 | 1.514616332 | -21.42410 | 145.68046 |
| 3D 14 | 0.15 | 32 | 6 | 31312 | 46.342849466 | 46.342851951 | -2.48543 | 10.51287 |
| 3D 38 | 0.5 | 10 | 4 | 15264 | 3.217034167 | 3.217040219 | -6.05253 | -45.95750 |
| 2D 50 | 0.25 | 25 | 6 | 64 | 5.530368818 | 5.530368816 | 0.00208 | -0.08234 |
| 3D 54 | 0.375 | 8 | 4 | 0 | — | stopped | empty | — |
| 3D 14 | 0.1 | 80 | 10 | 175012 | 106.900205384 | 106.900206140 | -0.75615 | 8.68304 |
| 3D 14 | 0.2 | 80 | 10 | 175012 | 25.405218746 | 25.405221287 | -2.54083 | 32.09705 |
| 3D 14 | 0.3 | 80 | 10 | 175012 | 10.695847658 | 10.695852451 | -4.79328 | 66.32249 |
| 3D 14 | 0.4 | 80 | 10 | 175012 | 5.677141000 | 5.677148141 | -7.14053 | 107.76674 |
| 3D 14 | 0.6 | 80 | 10 | 175012 | 2.216620545 | 2.216631855 | -11.30986 | 200.73956 |
| 3D 14 | 0.7 | 80 | 10 | 175012 | 1.514372623 | 1.514385576 | -12.95303 | 248.01257 |
| 3D 14 | 0.15 | 80 | 10 | 175012 | 46.342657359 | 46.342658919 | -1.55987 | 18.79765 |
| 3D 54 | 0.375 | 8 | 8 | 1274544 | 6.216541566 | 6.216560094 | -18.52768 | -85.91308 |
| 2D 50 | 0.25 | 25 | 8 | 2608 | 5.530362441 | 5.530362945 | -0.50363 | 5.78847 |

**Decision.** Failed the incremental test in every populated run. The initial 54-electron run stopped at the positive-norm check. Its time is unknown. The amended gap 8 included 1,274,544 triples and lost 18.53 µHa/e against product. Leading triples instead gained 40.38 µHa/e vs doubles. The 50-electron gap 6 gain of 0.00208 µHa/e was below threshold and disappeared at gap 8. The larger 14-electron space also failed throughout. No improvement over a pending entry met the gate. These results concern the finite determinant extension. [Particle and hole follow-up](../log/2026-12-30-X-blind-triples-hole-paths-Codex.md) replaces the blocked-path mean.
