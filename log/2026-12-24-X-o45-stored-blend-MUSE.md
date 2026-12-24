---
item: X-o45-stored-blend-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-24
system: E-150's 24 stored joint updates (spectra/data/svd*.json at ff4485b); research only
outcome: inconclusive
evidence: research only
branch: x-o45-stored-blend-muse
commit:
pr:
---

**What I tried:** O-45's still-open half. Read the 24 stored updates' per-mode delta/se/gamma/s as text via the GitHub API (no cloned code run; a sparse clone tripped an execution-risk check and was abandoned). Own-code quadratic model: lambda = 1+s (sum modes), 1-s (difference), 1 (complement); mu2 = (delta^2-se^2)+. Compared per-mode gamma (E-150), optimal global alpha, adaptive blend (beta from excess dispersion of delta^2/se^2, mean beta 0.38), oracle. Then a 400-rep parametric bootstrap (posterior mu draws, redrawn delta) to remove plug-in bias favouring gamma.

**Result:** Inconclusive (Muse) — measured, but the sign depends on the estimator. Plug-in quadratic gain/update: gamma 1.791, blend 1.725, global 1.669 (blend-gamma -0.066 ± 0.019 across updates, wins 3/24; blend-global +0.056 ± 0.020, wins 17/24). Bootstrap (honest redraw): blend-gamma +0.048 ± 0.006, blend-global +0.085 ± 0.002, blend beats gamma in 15/24 update means. Units are quadratic-model, not µHa/e: the trust cap and non-quadratic terms are absent (F302's stored joint gain was -2.88 µHa/e while its quadratic gain here is +9.5). Boundedness check: median max sigma_i^2/lambda_i = 0.23, but 4/24 updates exceed 1 and F302 reaches 1263 (s=0.987 difference mode) — exactly O-45's catastrophic regime, so per-mode plug-in is unsafe there without the cap.

**Checks that failed or were skipped:** No chain-split held-out evaluation — stored files carry only pooled delta/se, so no honest paired energy exists; that is why this is inconclusive (a number exists, estimator-dependent) rather than unresolved (no number) or failed. No wavefunction sampling, no PR.

**Why it worked or failed, if known:** Plug-in mu2 rewards alpha chosen from the same delta (gamma); bootstrap penalises that. Real stored SNR is heterogeneous enough that blend > global in both estimators.

**Worth retrying under other conditions?** Yes: rerun one stored update (F302 or S1141) with chain-split gradients, choose alpha on half the chains, paired-evaluate on the other half. Kill blend if held-out gain vs gamma <0 there.

**Does it replace anything?** No. Alternating (E-152) remains default; gamma shrinkage (E-150) not displaced.
