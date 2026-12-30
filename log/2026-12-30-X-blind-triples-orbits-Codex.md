---
item: X-blind-triples-orbits
agent: Codex
model: GPT-6 in ChatGPT Work
index_commit: 2c89666363bd30461dc0039c4792c5494e059146
system: Hubbard PBC 4x4 5+5 U=2,4,8,3,6 and 3x3 5+5, 4x3 3+3, 5x3 3+3 U=2,4,8. HEG2D/square_18_P_9_9_{0.1,0.5,1,2}, square_26_P_13_13_{0.1,0.5}, square_42_P_21_21_{0.1,0.5} and square 10 rs=0.35. HEG3D/sc_14_P_7_7_{0.1,0.2,0.3,0.4,0.6,0.7,0.15} and sc_38_P_19_19_0.5
method: answer-free symmetry orbits and a frozen leading triples correction from double excitations, deterministic projected Hamiltonian
prior: E-435 and its 66-electron miss, E-269, X-sc14-dense-records-muse, X-heg2d-dense-18-26-42
baseline: PR 21 at 1e96e096fb1ba7edc852a19a87fc9b7332173020 lattice/energy.py with geometric grouping only. For gases use the same truncated plane-wave doubles state with zero triples.
branch: research-index
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-30
control: passed free-sea, Hermitian hopping and reversed sign controls. The 4x4 has 28 pair classes. Gas symmetry error below 5e-15.
comparison: 10/11 additional Hubbard states gained over J plus optimized pairs. Leading gas triples gained in 16/17. Gates above 1e-7 t/site or Ha/e.
retry: Test a bounded strength selected from the parent alone in a new strong-coupling lattice sector. Check the screened gas expression separately.
outcome: mixed
evidence: research only
evaluator: V8 binary64 deterministic sums at 3fc4f585c80a5e330a2870c5ae908db4815f8623 with stage details below
artifacts: https://github.com/jjoshua2/open-problems/tree/2a6161623a3f6a8ffa4810b1acf013cc2978a6a8/research/blind-triples
commit: 2a6161623a3f6a8ffa4810b1acf013cc2978a6a8
pr: https://github.com/jjoshua2/open-problems/pull/21
---

# Predict Hubbard triples without exact inputs and test the leading gas expression

[Reservation](../claims/X-blind-triples-orbits.md) · [Study and commands](../research/blind-triples/README.md) · [Frozen work branch](https://github.com/jjoshua2/open-problems/tree/2a6161623a3f6a8ffa4810b1acf013cc2978a6a8/research/blind-triples) · [Elapsed milliseconds per batch](../research/blind-triples/times.json)

All rows use deterministic binary64 sums on V8. No chains, batch sampling, seeds, SE, burn-in or checkpoints. Hardware, processor billing and costs were unavailable. The shell failed at startup. GitHub branch refresh and equivalent header checks were used. No Python triage or official verifier run. The work branch is `research/blind-triples-orbits`. The archive here matches the scored files. Gas energies are per electron for spin-balanced periodic square or simple cubic cells. R is the squared plane-wave radius, gap is in units of 2π²/L². Positive gains mean lower energy. Listed comparisons require three quoted errors plus 1e−7 Ha/e.

## Lattice

[Source locked](https://github.com/jjoshua2/open-problems/commit/1d3f33100c1bdba8586eac9831eeb42eea0d7929) · [Predictions locked](https://github.com/jjoshua2/open-problems/commit/3fc4f585c80a5e330a2870c5ae908db4815f8623) · [References](../research/blind-triples/references.json) · [Exact-input removal in PR 21](https://github.com/jjoshua2/open-problems/commit/d13e9096dfdd692b7c1b40b0913f5d74ec5f19f2)

Run `node hubbard.js` and save [both parents](../research/blind-triples/predictions.json) before `node reference.js`. Only the reference pass uses a Lanczos solution. Full configuration sums use geometric symmetries, up to six Jastrow iterations, a pair Ritz step and a fixed unit correction. The table includes the weaker J parent and the optimized pair parent. The 4×4 U=2,4,8 controls were known. Other cases were new. The free-sea norm residual was below 5e−15. [All signs and sector gaps](../research/blind-triples/hubbard.csv).

| Cell | Each spin | U/t | Parent | Total t before | After | Gain t/site | Sector gap closed | Status |
|---|---:|---:|---|---:|---:|---:|---:|---|
| 3x3 | 5 | 2 | J | -10.788245320 | -10.789056338 | 0.000090113 | 6.16% | new pass |
| 3x3 | 5 | 2 | J+pairs | -10.800952872 | -10.801313626 | 0.000040084 | 79.63% | new pass |
| 3x3 | 5 | 4 | J | -6.233194343 | -6.244456474 | 0.001251348 | 19.47% | new pass |
| 3x3 | 5 | 4 | J+pairs | -6.284378230 | -6.287492659 | 0.000346048 | 46.66% | new pass |
| 3x3 | 5 | 8 | J | 1.045898345 | 0.972779271 | 0.008124342 | 30.92% | new pass |
| 3x3 | 5 | 8 | J+pairs | 0.864674202 | 0.892866432 | -0.003132470 | -51.01% | miss |
| 4x3 | 3 | 2 | J | -14.760107470 | -14.760185623 | 0.000006513 | 0.27% | new pass |
| 4x3 | 3 | 2 | J+pairs | -14.788864551 | -14.788930459 | 0.000005492 | 28.02% | new pass |
| 4x3 | 3 | 4 | J | -13.919079215 | -13.919615628 | 0.000044701 | 0.70% | new pass |
| 4x3 | 3 | 4 | J+pairs | -13.994532864 | -13.994888188 | 0.000029610 | 21.57% | new pass |
| 4x3 | 3 | 8 | J | -12.914474932 | -12.916016304 | 0.000128448 | 1.01% | new pass |
| 4x3 | 3 | 8 | J+pairs | -13.060637914 | -13.061213235 | 0.000047943 | 8.84% | new pass |
| 5x3 | 3 | 2 | J | -17.477815733 | -17.477896462 | 0.000005382 | 0.77% | new pass |
| 5x3 | 3 | 2 | J+pairs | -17.488244511 | -17.488278341 | 0.000002255 | 61.61% | new pass |
| 5x3 | 3 | 4 | J | -16.794870061 | -16.795525513 | 0.000043697 | 2.21% | new pass |
| 5x3 | 3 | 4 | J+pairs | -16.824129906 | -16.824375000 | 0.000016340 | 58.34% | new pass |
| 5x3 | 3 | 8 | J | -15.959078018 | -15.962055879 | 0.000198524 | 4.55% | new pass |
| 5x3 | 3 | 8 | J+pairs | -16.022561032 | -16.023482113 | 0.000061405 | 48.66% | new pass |
| 4x4 | 5 | 2 | J | -21.344688695 | -21.345504257 | 0.000050973 | 2.53% | control pass |
| 4x4 | 5 | 2 | J+pairs | -21.376307279 | -21.376769894 | 0.000028913 | 71.87% | control pass |
| 4x4 | 5 | 4 | J | -19.480885098 | -19.488960572 | 0.000504717 | 8.07% | control pass |
| 4x4 | 5 | 4 | J+pairs | -19.574626049 | -19.578474069 | 0.000240501 | 60.97% | control pass |
| 4x4 | 5 | 8 | J | -17.278561835 | -17.313699864 | 0.002196127 | 15.16% | control pass |
| 4x4 | 5 | 8 | J+pairs | -17.476865333 | -17.486653009 | 0.000611730 | 29.22% | control pass |
| 4x4 | 5 | 3 | J | -20.328117946 | -20.331428606 | 0.000206916 | 5.16% | new pass |
| 4x4 | 5 | 3 | J+pairs | -20.389680361 | -20.391413215 | 0.000108303 | 67.15% | new pass |
| 4x4 | 5 | 6 | J | -18.186964389 | -18.209291838 | 0.001395466 | 13.03% | new pass |
| 4x4 | 5 | 6 | J+pairs | -18.339916354 | -18.348405788 | 0.000530590 | 46.02% | new pass |

The post-lock references in the sea sector stabilized within 3.2e−13 t over the last 20 steps. No global sector proof. The reversed correction raised every parent. Full prediction and reference times in geometry order were 0.086, 0.318, 1.197, 139.255 s and 0.072, 0.248, 0.829, 74.501 s. The 4×4 controls recover the rounded 72%, 61%, 29%. For 3×3 U=8 both signs lose with free pairs. The unmodified result stays in the table. The separate Python regression remains unrun.

## Leading gas test

`node gas.js` uses [fixed cutoffs](https://github.com/jjoshua2/open-problems/commit/3fc4f585c80a5e330a2870c5ae908db4815f8623) and the doubles residual divided by the negative triple kinetic gap. [Raw values](../research/blind-triples/gas-results.json) · [Compared targets](../research/blind-triples/targets.csv). Same Hamiltonian for every state within each cell. The reverse sign raised all 17 energies.

| Cell | rₛ | R | Gap | Doubles Ha/e | Triples Ha/e | Gain µHa/e | Gate |
|---|---:|---:|---:|---:|---:|---:|---|
| 2D 10 | 0.35 | 25 | 8 | 2.187526290 | 2.186573056 | 953.2342 | pass |
| 2D 18 | 0.1 | 25 | 8 | 40.148225778 | 40.148213784 | 11.9944 | pass |
| 2D 18 | 0.5 | 25 | 8 | 0.514194091 | 0.514107107 | 86.9839 | pass |
| 2D 18 | 1 | 25 | 8 | -0.232319650 | -0.232351023 | 31.3731 | pass |
| 2D 18 | 2 | 25 | 8 | -0.243914070 | -0.243703579 | -210.4903 | miss |
| 2D 26 | 0.1 | 29 | 6 | 45.833376327 | 45.833308803 | 67.5240 | pass |
| 2D 26 | 0.5 | 29 | 6 | 0.769338138 | 0.769258961 | 79.1768 | pass |
| 2D 42 | 0.1 | 32 | 12 | 42.202503399 | 42.202491086 | 12.3134 | pass |
| 2D 42 | 0.5 | 32 | 12 | 0.637106824 | 0.637092813 | 14.0112 | pass |
| 3D 14 | 0.1 | 32 | 6 | 106.900405808 | 106.900388528 | 17.2801 | pass |
| 3D 14 | 0.2 | 32 | 6 | 25.405432051 | 25.405370472 | 61.5787 | pass |
| 3D 14 | 0.3 | 32 | 6 | 10.696085813 | 10.695963265 | 122.5480 | pass |
| 3D 14 | 0.4 | 32 | 6 | 5.677412096 | 5.677220418 | 191.6786 | pass |
| 3D 14 | 0.6 | 32 | 6 | 2.216969496 | 2.216639028 | 330.4681 | pass |
| 3D 14 | 0.7 | 32 | 6 | 1.514762013 | 1.514369471 | 392.5420 | pass |
| 3D 14 | 0.15 | 32 | 6 | 46.342862464 | 46.342825728 | 36.7358 | pass |
| 3D 38 | 0.5 | 10 | 4 | 3.216994262 | 3.216966173 | 28.0883 | pass |

**Decision.** 8/9 in 2D and 8/8 in 3D helped. The 18-electron rₛ=2 result failed. Of 15 listed primary points, doubles passed the three-error threshold in 13 and leading triples in 14. Only 3D N=14 at rₛ=0.7 crossed the gate. The other two densities were off-grid. No pending entry was beaten. This finite-support screen leaves the trained states untested. [Screened follow-up](../log/2026-12-30-X-blind-triples-screened-Codex.md).
