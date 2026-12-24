---
item: X-refit-37p40-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-24
system: HEG2D square_37_P_37_0_40
outcome: failed
evidence: own sampling
branch: muse-refit-37p40-20261224
commit: none
pr: none
---

**What I tried:** Claimed before work (`7ae7c9c` on research-index; FAILED/OVERTAKEN/library INDEX searched by text, lib.py not run — cloned index tripped execution-risk check). Built the 35-parameter capped three-electron SJB family (per-electron cap 0.5*tanh(w/0.5)) that refitted well at 57/30 and 69/20, starting from the 57/30 refitted coefficients with u/eta least-squares fitted to the rs-scaled sibling functions (u_t(r)=(40/30)u_s(0.75r), eta_t(r)=eta_s(0.75r); max fit error 0.006/0.0025). Own C evaluator/sampler adapted from the 57/30 Muse kernel (N=37 closed shell e<=10, rs=40); FD local-energy check agrees to <0.01 uHa/e, O_k FD agrees except one ill-scaled coefficient. Five SR rounds on direct samples (128 chains x 128, thin 8, trust radius 0.05-0.15 chosen by reweighting, ridge 0.03); after round 3 the family was extended to 49 parameters (plane-wave shells |m|^2=1,2,4,5,8,9,10,13 and three-body widths 0.8,1.2,2,3,4.5 rs, new coefficients zero; parity vs 35-param kernel exact to 3e-14 in log|psi|).

**Result:** Bank energies (uHa/e, own sampling): start -24417.2 +- 2.9, round2 -24434.3 +- 2.3, round3 -24442.9 +- 2.1, round5 (49-param) -24445.7 +- 2.1. Fresh confirmation of the round-5 state from uniform starts (128 chains x 128, seed 2026122411): **-24444.1 +- 2.0 uHa/e**, sd 66.8, split R-hat E 1.097 / log|psi| 1.183, halves -24441.3/-24446.8. That is **8.7 +- 2.7 uHa/e above** the current PR #17 entrant (-24452.8 +- 1.8, extended neural SJB capped, own short verifier run), a resolved negative at ~3.2 sigma, and 65.6 below listed -24378.5. Cap scan (0.25-1.0) and c3 rescaling on a bank subset gave no gain. **No PR change; #17 untouched.**

**Checks that failed or were skipped:** No submission, so compression/crowded-start/export/verifier gates not run on the candidate. Slow modes (R-hat > 1.09) inflate absolute bars; the gap to #17 is nevertheless resolved at the stated level. c3 coefficients grew large (up to ~31) with the cap saturating, a sign the family wants more three-body strength than the cap allows at this density.

**Why it worked or failed, if known:** The explicit capped three-electron family plateaus ~9 uHa/e above the 1017-parameter neural state at 37/40, unlike 57/30 and 69/20 where it beat the transferred states. Gains per round fell 17 -> 9 -> 2 -> 5 (extension) -> 1.

**Worth retrying under other conditions?** Only with a stronger form (iterated backflow per X-iterated-backflow-polarized, which plans 37e later, or a displacement layer); more SR rounds in this family are saturated. Outcome **failed** (Muse): measured, resolved above the entrant, not inconclusive and not unresolved.

**Does it replace anything?** No.
