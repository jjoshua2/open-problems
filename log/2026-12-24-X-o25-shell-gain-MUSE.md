---
item: X-o25-shell-gain-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-24
system: 2D HEG shell-gain model, archived rs10 gains N=37..114, target 256e rs10 (no sampling)
outcome: inconclusive
evidence: research only
branch: o25-shell-gain-muse
commit:
pr:
---

**What I tried:** O-25 still-open half: price the missing Fourier-shell band (8 shells q8=0.799 scaled at N=256 to qcut=2.0, 36 shells) against the locked prediction of paired gain >=10 uHa/e at 256/10. Own-code fit of archived eight-shell gains at rs10 (E-027: 49e pol 4.39, 81e pol 15.56, 98e bal 25.01; V-020: 37e pol 2.50, 57e pol 7.64, 74e bal 12.89, 113e pol 65.90, 114e bal 39.11 uHa/e) to gain = s_pol * integral_0^q8 w(q)dq, w=A q^a exp(-q/q0), plus RPA plasmon band-fraction cross-check. Library INDEX text search first (shell-count-scaling); FAILED/OVERTAKEN/log searched (F-030, F-075, E-027, V-020). Cloned research-index tripped execution-risk check: text only, API pushes, library/lib.py not run.

**Result:** The band-integral model is rejected by the calibration data itself. Best fit (A=230, a=0.007, q0=0.077, s_pol=0.21) concentrates w at q<0.08 and predicts N-independent gains 17.3 balanced / 3.6 polarized, with residuals up to 18x (113e polarized: 65.90 measured vs 3.6 predicted). Eight-shell gain grows steeply with N (log-log slope 2.54 balanced, 2.87 polarized) even as q8=12.78/sqrt(N) shrinks, so it is not a band integral with N-independent weight; the naive missing-band estimate (~0.0006 uHa/e) is meaningless and not claimed. RPA cross-check: missing band 0.799<q*rs<2.0 carries 1.11x the low band (Hartree-subtracted variant). With balanced eight-shell gain monotone in N (12.89/25.01/39.11 at 74/98/114e), a missing-band gain above 10 at 256e is plausible but not measured. Outcome inconclusive (Muse): a model number exists and straddles/fails its own calibration; not unresolved (work was done) and not failed (locked prediction not decisively missed).

**Checks that failed or were skipped:** No sampling, no state built, no PR. Bootstrap/LOO of the rejected model not reported as evidence. Power-law extrapolation of eight-shell gain to 256e (298 balanced) is not claimed; saturation must intervene.

**Why it worked or failed, if known:** Per-shell value grows with N, likely because denser mode spacing / shrinking overlap with local terms changes what shells add; q8 alone does not price them.

**Worth retrying under other conditions?** Yes: the decisive paired 36-vs-8 shell run at 256/10, or shell-count scans (8/18/36) at fixed N=114 rs10 to measure gain vs qcut at fixed N before extrapolating in N.

**Does it replace anything?** No. It bounds how O-25's locked prediction may be argued; counting result stands.
