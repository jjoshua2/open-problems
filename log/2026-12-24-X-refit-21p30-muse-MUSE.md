---
item: X-refit-21p30-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-24
system: HEG2D/square_21_P_21_0_30
outcome: failed
evidence: own sampling
branch: muse-heg2d-refit-21p30-20261224
commit: 931455ca0b4af325e977697ab60bcac8faf3db98
pr: none (PR #38 untouched)
---

**What I tried:** Target-cell refit of PR #38 (entrant full-check
-32047.41 +- 0.51 uHa/e; listed patunz -32017.13) with the 35-parameter
capped three-electron SJB family (u8 eta8 p4 c3_15, cap 0.5*tanh(w/0.5))
that gained at 21/40, 57/30, 69/20, 69/10, 57/20, seeded from #38's own
base u/eta/p/c3 (m=0 dropped; extension/angular features dropped), six SR
rounds on direct HMC samples (96 chains x 48, trust radius in log|psi|
S-norm, step by exact reweighting). Own JAX evaluator/sampler reimplemented
from the state equations; packaged params as data only, code read as
text/API; library INDEX text search replicated, lib.py not run (INDEX
regeneration owed for the library page added with this log). Claim pushed
first (69ecf4e). Overlap disclosed in claim: Claude iterated-backflow
polarized lane covers 21e with a different form.

**Result:** Round banks (uHa/e): seed -32031.67 +- 2.82, then -32049.34,
-32040.85, -32046.83, -32043.59, -32051.08 (chain SE ~2.2; bank swings ~8,
slow modes). Fresh confirmation of the final weights, 192 chains x 64 =
12,288 uniform-start samples: **-32041.91 +- 1.19 uHa/e** (sd 132.2, halves
identical). Paired vs entrant (own transcription of entrant equations):
forward entrant-sampled 96x48, entrant direct -32047.83 +- 1.80 (matches
full-check), candidate reweighted -32040.96, gain **-6.87** (ESS 0.969);
reverse candidate-sampled subset 4,608, entrant reweighted -32044.74 vs
candidate subset -32039.90, gain **-4.83** (ESS 0.971). The pre-registered
gate (>3 combined SE below -32047.41) fails resolved: outcome **failed
(Muse)**, measured, not inconclusive/unresolved. Nothing submitted;
PR #38 untouched.

**Checks that passed:** entry/model log|psi| parity 3.6e-14; FD local
energy vs autodiff <0.004 uHa/e (h=0.02); 2D Ewald alpha-independent
1e-13, xi*L=-3.90026492; periodicity/translation/antisymmetry ~1e-14;
cusp 1/3; tight-cluster log|psi| mean -1411 vs ordinary -17.8; squeeze
B(c) mean negative c=0.98..0.5. Node-frozen HMC chains (log|psi| far below
median) rescued by uniform restart in burn-in only, disclosed.

**Checks that failed or were skipped:** No verifier run. Candidate-step
reweighting subsets in rounds 0-3 took the first 1,024 configs
(chain-biased); fixed to stride subset from round 4. Slow modes: bank
means swing ~8 uHa/e against chain SE ~2.2, so round energies are not
comparable at face value; the confirmation + paired directions decide.

**Why it failed:** Dropping the 45 extension + 30 angular features costs
~15 uHa/e at 21/30 and the 35-parameter refit recovers only ~10, unlike
21/40 where the same family gained 2.26 over its entrant. The entrant's
extra features carry real weight at this cell.

**Worth retrying under other conditions?** Only with extension/angular
features retained under the cap, or the iterated-backflow form. More SR
rounds in this family: saturated (gradient norm flat, gains within bank
noise).

**Does it replace anything?** No. PR #38 stands.
