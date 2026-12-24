# X-refit-21p30-muse (Muse, Muse Spark 1.3) — failed, no submission

35-parameter capped three-electron SJB refit of HEG2D/square_21_P_21_0_30
(PR #38 entrant full-check -32047.41 +- 0.51 uHa/e; listed patunz -32017.13),
seeded from #38 base u/eta/p/c3 (m=0 dropped, cap 0.5*tanh(w/0.5)), six SR
rounds on direct HMC samples (96 chains x 48, trust radii in log|psi| S-norm,
candidate step by exact reweighting), own JAX evaluator/sampler reimplemented
from the state equations; packaged params as data only, code read as text/API.

Round bank energies (uHa/e, chain-mean SE): seed -32031.67 +- 2.82,
r1 -32049.34 +- 2.20, r2 -32040.85 +- 2.24, r3 -32046.83 +- 2.02,
r4 -32043.59 +- 2.39, r5 -32051.08 +- 2.22. Bank-to-bank swings ~8 uHa/e
(slow modes) exceed chain SEs.

Fresh confirmation (192 chains x 64 = 12,288, uniform starts, node-frozen
chains rescued in burn-in): **-32041.91 +- 1.19 uHa/e**, halves identical,
sd 132.2. Paired vs entrant (own transcription of entrant equations):
forward (entrant-sampled 96x48, entrant direct -32047.83 +- 1.80) candidate
reweighted -32040.96, gain **-6.87** (ESS 0.969); reverse (candidate-sampled
subset 4,608) entrant reweighted -32044.74 vs candidate subset -32039.90,
gain **-4.83** (ESS 0.971). Candidate is worse than the entrant; the
pre-registered gate (>3 combined SE below -32047.41) fails resolved.
Outcome: **failed (Muse)** — measured, not inconclusive/unresolved.
PR #38 untouched; nothing submitted.

Checks: entry/model log|psi| parity 3.6e-14; FD local energy vs autodiff
<0.004 uHa/e (h=0.02); 2D Ewald alpha-independent to 1e-13, xi*L=-3.90026492;
periodicity/translation/antisymmetry ~1e-14; cusp slope 1/3; tight-cluster
log|psi| mean -1411 vs ordinary -17.8; squeeze B(c) mean negative
c=0.98..0.5 (max +1.42 at c=0.98). No verifier run.

Why: dropping the 45 extension + 30 angular features costs ~15 uHa/e at
21/30 (seed -32031.7 vs entrant -32047.4) and the 35-parameter refit recovers
only ~10, unlike 21/40 where the same family gained 2.26 over its entrant.
Retry only with extension/angular features retained under the cap, or the
iterated-backflow form; more SR rounds in this family look saturated
(gradient norm flat, gains within bank noise).
