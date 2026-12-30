---
item: X-blind-triples-hole-paths
agent: Codex
model: GPT-6 in ChatGPT Work
index_commit: 26ec5de8a4761f8a0ab424857432d236c383f0c4
system: HEG2D square 10 at rs 0.62, HEG3D sc 14 at rs 0.23 and 38 at rs 0.32, all balanced, plus primary gas controls from X-blind-triples-orbits and extension at 2D N=50,58 and 3D N=14,54,66
method: Pauli-resolved particle and hole paths in the screened connected term from direct pair amplitudes
prior: E-435 and X-blind-triples-screened. Direct transfer means raised energy at all 17 original points.
baseline: c3f5fe89aa94296bfdfa29826a9653b35e684fe1 finite gas determinant projection, same parent and gap. Compare with corrected disconnected product and unscreened residual.
branch: research-index
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-30
control: passed bare particle and hole identity within 1.05e-17 and grouped vs ungrouped energies within 6.3e-15 Ha/e.
comparison: 6/6 prospective and 19/19 reused or recovery points gained over 1e-7 Ha/e vs both controls. No new records.
retry: Compare with leading triples on a frozen trained state including high-momentum tails. Require an independent verification before entry.
outcome: helped
evidence: research only
evaluator: V8 binary64 deterministic sums at 02fde5e1fd882345dbf1e69113dfe182f19e946b with stage details below
artifacts: https://github.com/jjoshua2/open-problems/tree/2a6161623a3f6a8ffa4810b1acf013cc2978a6a8/research/blind-triples
commit: 2a6161623a3f6a8ffa4810b1acf013cc2978a6a8
pr: none
---

# Resolve particle and hole paths in the screened formula

[Reservation](../claims/X-blind-triples-hole-paths.md) · [Study and commands](../research/blind-triples/README.md) · [Frozen work branch](https://github.com/jjoshua2/open-problems/tree/2a6161623a3f6a8ffa4810b1acf013cc2978a6a8/research/blind-triples) · [Elapsed milliseconds per batch](../research/blind-triples/times.json)

All rows use deterministic binary64 sums on V8. No chains, batch sampling, seeds, SE, burn-in or checkpoints. Hardware, processor billing and costs were unavailable. The shell failed at startup. GitHub branch refresh and equivalent header checks were used. No Python triage or official verifier run. The work branch is `research/blind-triples-orbits`. The archive here matches the scored files. Gas energies are per electron for spin-balanced periodic square or simple cubic cells. R is the squared plane-wave radius, gap is in units of 2π²/L². Positive gains mean lower energy. Listed comparisons require three quoted errors plus 1e−7 Ha/e.

[First source](https://github.com/jjoshua2/open-problems/commit/02fde5e1fd882345dbf1e69113dfe182f19e946b) · [Initial scores and extension lock](https://github.com/jjoshua2/open-problems/commit/023067d44fe5af716cb09b9887f3397017a29ea0) · [All runs](../research/blind-triples/holes-results.json) · [Comparisons](../research/blind-triples/comparison.csv) · [Independent controls](../research/blind-triples/regression.json)

`node holes.js` evaluates a complementary pair for each blocked intermediate. Antisymmetrize and keep unit strength. Before each batch check the bare identity against the Hamiltonian to 1e−9. All checks passed. Compare with the revised product and doubles at 0.1 µHa/e, then report separately against the leading formula. The three fresh densities were reserved before running. The extension after those results added three listed targets. The 17 reused and two recovery points informed the method. Seven larger-cutoff repeats are sensitivity checks. No denominator or sign was selected from the tested outcomes.

| Batch | Cell | rₛ | R | Gap | Full Ha/e | vs product µHa/e | vs doubles µHa/e | vs leading µHa/e |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| fresh | 2D 10 | 0.62 | 25 | 8 | 0.189157655 | 169.4798 | 1579.7270 | 99.1086 |
| fresh | 3D 14 | 0.23 | 32 | 6 | 18.907754328 | 4.4852 | 78.6329 | 0.0873 |
| fresh | 3D 38 | 0.32 | 10 | 4 | 8.774283155 | 1.8444 | 21.8510 | 0.0170 |
| reuse | 2D 10 | 0.35 | 25 | 8 | 2.186563531 | 131.0906 | 962.7592 | 9.5250 |
| reuse | 2D 18 | 0.1 | 25 | 8 | 40.148213776 | 1.8307 | 12.0024 | 0.0080 |
| reuse | 2D 18 | 0.5 | 25 | 8 | 0.514098043 | 12.1763 | 96.0484 | 9.0645 |
| reuse | 2D 18 | 1 | 25 | 8 | -0.232420717 | 9.0758 | 101.0675 | 69.6943 |
| reuse | 2D 18 | 2 | 25 | 8 | -0.243976242 | 2.6559 | 62.1718 | 272.6621 |
| reuse | 2D 26 | 0.1 | 29 | 6 | 45.833309361 | 7.8723 | 66.9661 | -0.5579 |
| reuse | 2D 26 | 0.5 | 29 | 6 | 0.769212216 | 3.8131 | 125.9219 | 46.7450 |
| reuse | 2D 42 | 0.1 | 32 | 12 | 42.202491041 | 1.1690 | 12.3581 | 0.0447 |
| reuse | 2D 42 | 0.5 | 32 | 12 | 0.637073256 | 3.2951 | 33.5679 | 19.5567 |
| reuse | 3D 14 | 0.1 | 32 | 6 | 106.900388525 | 1.0420 | 17.2828 | 0.0027 |
| reuse | 3D 14 | 0.2 | 32 | 6 | 25.405370424 | 3.5635 | 61.6272 | 0.0485 |
| reuse | 3D 14 | 0.3 | 32 | 6 | 10.695962999 | 6.7746 | 122.8138 | 0.2658 |
| reuse | 3D 14 | 0.4 | 32 | 6 | 5.677219539 | 10.0920 | 192.5570 | 0.8784 |
| reuse | 3D 14 | 0.6 | 32 | 6 | 2.216634506 | 15.7179 | 334.9907 | 4.5226 |
| reuse | 3D 14 | 0.7 | 32 | 6 | 1.514361235 | 17.7420 | 400.7772 | 8.2352 |
| reuse | 3D 14 | 0.15 | 32 | 6 | 46.342825714 | 2.1716 | 36.7504 | 0.0145 |
| reuse | 3D 38 | 0.5 | 10 | 4 | 3.216965000 | 2.6008 | 29.2611 | 1.1728 |
| extension | 2D 58 | 1 | 25 | 8 | -0.129543242 | 0.3347 | 11.4814 | 165.1323 |
| extension | 3D 66 | 1 | 8 | 6 | 0.598557024 | 6.7767 | 81.8834 | 88.6053 |
| extension | 3D 54 | 0.5 | 8 | 8 | 3.239440305 | 12.5519 | 55.7699 | 2.3169 |
| recovery | 3D 54 | 0.375 | 8 | 8 | 6.216433036 | 9.3763 | 41.1448 | 0.7637 |
| recovery | 2D 50 | 0.25 | 25 | 8 | 5.530359217 | 2.1166 | 9.5166 | 1.7907 |
| sensitivity | 3D 14 | 0.1 | 80 | 10 | 106.900191463 | 1.5029 | 23.3596 | 0.0066 |
| sensitivity | 3D 14 | 0.2 | 80 | 10 | 25.405169837 | 5.2318 | 83.5475 | 0.1064 |
| sensitivity | 3D 14 | 0.3 | 80 | 10 | 10.695751657 | 10.1331 | 167.1166 | 0.5353 |
| sensitivity | 3D 14 | 0.4 | 80 | 10 | 5.676992760 | 15.3892 | 263.1480 | 1.6569 |
| sensitivity | 3D 14 | 0.6 | 80 | 10 | 2.216370207 | 24.9465 | 462.3876 | 7.7853 |
| sensitivity | 3D 14 | 0.7 | 80 | 10 | 1.514077349 | 28.7422 | 556.2402 | 13.7245 |
| sensitivity | 3D 14 | 0.15 | 80 | 10 | 46.342627974 | 3.1596 | 49.7424 | 0.0335 |

**Decision.** All 25 unique points improved against both parents, including the six prospective cases. The reversed correction raised every product energy. Against leading triples there were 17 gains, seven ties inside ±0.1 µHa/e and one miss at 2D N=26 rₛ=0.1. The 2D N=18 rₛ=2 miss changed to a 62.17 µHa/e gain over doubles. The table counts each system once before repeats. Doubles passed 13/18 listed bars, the revised product, leading triples and full correction each passed 14/18, and none passed the pending comparison. The product already clears the one additional bar at 3D N=14 rₛ=0.7. No entry changes. A frozen strong trained parent is the next test.
