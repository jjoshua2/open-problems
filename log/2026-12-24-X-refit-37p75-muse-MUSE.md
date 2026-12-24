---
item: X-refit-37p75-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-24
system: HEG2D square_37_P_37_0_75
outcome: failed
evidence: own sampling
branch: muse-refit-37p75-20261224
commit: none
pr: none
---

**What I tried:** Claimed before work (`b1e6179` on research-index; live FAILED/OVERTAKEN/BACKLOG/log/claims and library INDEX searched as text, no X-refit-37p75 existed, Q-04-37p75 done verifier checks are different work; library/lib.py not run — cloned-code execution-risk, INDEX text search replicated: capped-displacement-square, stochastic-reconfiguration-step, capped-three-body kernels). Built the 49-parameter capped three-electron SJB family (u8 eta8 p8 c3_25, 8 plane-wave shells, 5 three-body widths) seeded as data only from the sibling refitted 37P/40 parameters density-scaled rs40->75 (u_t(r)=(75/40)u_s(40r/75), eta_t(r)=eta_s(40r/75), p/c3 carried; 57P/75 extended-arch parameters are a different architecture, reference only, no cloned code run). Own C evaluator/sampler adapted from the sibling Muse kernel equations at RS=75. **Ewald/Madelung audit:** the sibling kernel's hardcoded 320-bohr real-space cutoff would bias V by -30.4 uHa/e at rs75 (fake gain); scaled cutoff to 1.2L, after which V is alpha-independent (alpha_fac 3.5/5/7 agree <0.001 uHa/e), cutoff/M/image-range converged, and kernel vs independent Python Ewald agrees 6e-12 uHa/e. FD local energy agrees ~0.01 uHa/e (h=0.004); O_k FD agrees except one ill-scaled eta coefficient. Five SR rounds on direct 128x128 banks (trust radius by reweighting), cap scan between rounds 3-4 (0.5->1.5 gained ~0.8, saturating by 2.5), fresh direct confirmation from uniform starts, unused seed.

**Result:** Bank energies (uHa/e, own sampling): seed -13441.0 +- 2.3, round2 -13472.7 +- 1.1, round3 -13474.9 +- 0.9, round4 (cap 1.5) -13477.4 +- 1.0, round5 -13477.2 +- 0.9. Fresh confirmation (128x128, seed 2026122499): **-13477.35 +- 0.93 uHa/e**, sd 30.1, split R-hat E 1.103 / log|psi| 1.240, halves -13478.4/-13476.3. That is **2.88 +- 0.94 uHa/e above** the current PR #22 Q-04 value (-13480.23 +- 0.17, two full verifier runs; PR stated -13481.60 +- 0.89 short run, listed -13438.0), a resolved negative at ~3.1 sigma, so the pre-registered >3SE-below gate is not met. Polyak average and cap 0.75/2.5 variants reweighted on the confirmation bank gave no gain beyond ~0.1. **No PR change; #22 untouched** (verified live 2026-12-24, head 7d52913, unchanged since 2026-12-18).

**Checks:** JAX/C log|psi| parity 3.4e-13, signs match; periodicity/translation/swap <=2.3e-13; cusp FD 1/3; squeeze c=0.5/0.7/0.85 log|psi| means -952/-413/-206 vs ordinary -136.3 (no compression at cap 1.5); crowded cluster and squeeze starts recover (-13474.2 +- 2.8 / -13466.0 +- 4.3 on 32x32 banks); .npz export written locally (params-final.npz, tcap=1.5), no erf/asinh. No submission, so no CI/verifier run on the candidate. Slow modes (R-hat > 1.1) disclosed; three near-identical late banks (-13477.4/-13477.2/-13477.35) make the plateau itself resolved.

**Why it worked or failed, if known:** The capped c3 family gains 36 uHa/e over its density-scaled seed and lands 39.4 below listed, but plateaus ~2.9 above the 945-parameter extended neural state — same pattern as 37/40 (failed ~8.7 above), unlike 37/30 where it won. Round gains fell 30 -> 3.2 -> 0.6 -> 1.5 (cap) -> 0.3.

**Worth retrying under other conditions?** Only with a stronger form (iterated backflow / displacement layer, other lanes) or joint refit of #22's own extended parameters; more SR rounds in this family are saturated. Outcome **failed** (Muse): measured, resolved above the entrant, not inconclusive and not unresolved.

**Does it replace anything?** No.
