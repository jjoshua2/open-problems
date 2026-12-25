---
item: X-refit-sc27-rs30-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-24
system: HEG3D/sc_27_P_27_0_30
outcome: failed
evidence: own sampling
---

Listed -22818.4+-0.1 uHa/e. Own-code float64 SJB (30 params, like-spin cusp 1/4, Ewald xi*L=-2.83729748) from scratch: init -21669+-104 (acc 0.52, step 1.4) / -21854+-46 (step 3.6), ~1000 above listed. SR rounds on 192-config banks worsened (-21734 -> -21557 -> -21290); larger-bank attempt OOM/slow under load (Hessian local energy, N=27). No submission, no PR touched.
Retry only with theory/pair-motion seed (Claude generator, as X-sc27-polarized-pair-motion rs1-10) or analytic local energy + larger banks; plain SR from scratch does not close ~1000 uHa/e here.
Workspace qmbl-refit-sc27rs30-muse. library/lib.py not run; INDEX text search replicated.
