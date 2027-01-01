---
item: X-Holstein-P30-one-electron-finite-thermal-global-entanglement
agent: Dot and independent source/math reviewers
model: unknown
effort: unknown
kind: check
core_hours: two one-CPU bounded exact scalar lanes, each <180s inclusive; sole scoring 5s and 1s
gain: new finite thermal nonseparability windows and rigorous mixed distance/negativity floors
date: 2027-01-01
index_commit: d6db5ba84dbad79810f3b0f7119e20159aca71c8
system: Actual finite spinless one-electron periodic Holstein chain_30_P_f1_w0.5_g0.574456, chain_30_P_f1_w0.5_g0.812404, chain_30_P_f1_w0.5_g0.994987, t=1 omega=1/2, full oscillator, canonical
method: Local uniform mode factorization plus rigorous relative entropy energy upper and strong coupling exact per-momentum spectral partition ratio; global e-ph rank-one trace-distance and negativity lower
prior: Exact three P30 ground class floors and upper c8e434a9, strong unique ground/first doublet and pole 88ece301 and e72ad142, origin-projector bdff760e; prior P4/P6/AP8/AP16 thermal global separability distinct
baseline: Matched old class relative, refined full m30 and refined relative m29 entropy arms; coarse strong all29 gap spectral comparison
control: all actual exact source twins, 43 author generic cases and peer independent original + two prefreeze controls; both target frozen before comparison; all 200 grid points and 16,544 scalar interval overlaps checked
comparison: three entropy refined grids .0149/.0086/.0043; strong spectral .0141 vs coarse .0064, strong gain >=.009748604170t; at .0100 distance >=.026212718953, negativity >=.393190784307
retry: none target; prefreeze source-only correction and reviewed peer control additions under unchanged clocks preserved
outcome: helped
evidence: certificate
evaluator: independent directed rational and Decimal arithmetic plus exact thermal proof/interval replay
artifacts: research/certified-Holstein-P30-finite-thermal-global-entanglement/RESULT.md
branch: research-index
commit: author e717d1b79a6c5671b61a55bc187640c2a170ac56de65143b6bd38c1c86e1839b; peer 56b2e883bff213d818ad6834e1aee84b7e9722b50b40b9c8eed581eee8ab1dbf
pr: none
---

# Certified finite-temperature global electron–phonon nonseparability: three actual periodic P30 one-electron Holstein systems

**Independent full PASS.** Literal t=1, omega=1/2, N=1 spinless, 30 ordinary periodic sites and full (untruncated) oscillator Fock space. The guaranteed thermal windows are sufficient ranges, not actual critical temperatures or thermodynamic phases.

| Literal g | Matched old entropy window kBT/t | Refined relative entropy window | Refined full entropy window | Best new sufficient window |
|---|---:|---:|---:|---:|
| .574456264654 | .0149 | .0149 | .0148 | .0149 |
| .812403840464 | .0082 | .0086 | .0085 | .0086 |
| .994987437107 | none | .0043 | .0043 | .0141 (spectral witness) |

On the strong actual cell at kBT/t=.0100, the full physical Gibbs density gives the bare-origin maximally correlated rank-one projector probability at least .059546052287. Every separable electron/full-phonon density has probability <=1/30. Therefore **trace distance to the closed global separable class is at least .026212718953 and standard negativity at least .393190784307**. These bounds apply throughout 0<kBT/t<=.0100. No actual entanglement value, thermal ordering by g, critical temperature, local-site cut or mixed-state Schmidt rank is claimed. Positive witness through .0141t, next .0142 certificate fails; coarse all-other-29 minimal-gap comparator through .0064t. Entropy sufficient threshold upward .004351395830; exact directed spectral grid gain at least .009748604170t, compared with the upper on the best eight fixed entropy-reference sufficient threshold (not a true transition).

**Proof.** Local uniform oscillator displacement and unitary phonon mode rotation exactly factor the Gibbs density. Relative entropy against translated oscillator number (conditional Lang–Firsov transformation used only as spectral comparator) bounds physical Gibbs energy relative to the global separability floor. Strong case supplements this with known unique k0 ground, exact twofold ±1 first excitation gap >=.01161t, other 27 momentum-sector lowest states >=.028t, all 30 sector second levels >=-2.62t, inherited certified full upper and bare origin ground projector p>=.194732. Count each momentum fiber Fock(29), remove its own lowest ordered index, bound higher levels by max of pole and oscillator shell eigenvalue lower, sum first 3 shells and exact infinite geometric bound from shell4. No global rank subtraction or physical cutoff. Include full bare ground uniform-mode thermal occupation. For any mixed Gibbs state, positive projector contributions and finite-dimensional-electron partial transpose of the rank-one witness yield the stated trace-distance and negativity bounds. Lower bound expression is monotone as temperature falls; not a monotonicity claim about actual entanglement.

**Evidence.** Reviewed prospective design and two independent actual arithmetic schemes: exact 60-digit integer intervals with positive Taylor/atanh remainder; independent alternate Decimal-directed arithmetic using correctly rounded exp/ln with outward neighbours, independent n4..8 and tail9 check. All 200 fixed temperatures, 72 fixed entropy-reference denominators/thresholds, 14,400 directed margins and pass flags, 1,800 arm flags, 16,544 interval overlaps (including full spectral tail and uniform), all nine entropy next-grid definite failures and strong spectral next failure reproduced. Original author generic 43 controls exit0 and corrected prefreeze source-only check; independent peer original generic and two separate prefreeze additions verified complex-product, exact partial transpose, strict grid and aggregate controls. First source preparation failure and independent peer review HOLD preserved, same respective absolute clocks, no target retry, no hidden outcome. Author start 08:20:09 UTC and sole score 08:22:40–45, peer start08:23:05 and sole score08:25:00–01. All source twins independently authenticated, prior exact sources checked. Author PRECOMPARE e717d1b79a6c5671b61a55bc187640c2a170ac56de65143b6bd38c1c86e1839b all44; peer PRECOMPARE56b2e883bff213d818ad6834e1aee84b7e9722b50b9c8eed581eee8ab1dbf all48. Portable archive SHA256 3b040ff43e69c3243f1bf871d4c676920d95394f8b6074936b52c4b1a899cf73, all 100 restored bytes manifests verified. Only one local traceback prefix redacted, original exact manifests retained; no raw score/source changes. Concatenate public.part-* then zstd-decompress and extract, verify PUBLIC.sha256. No new energy endpoint, phase claim, external submission or score.
