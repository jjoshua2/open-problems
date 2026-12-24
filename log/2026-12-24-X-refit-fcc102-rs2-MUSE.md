---
item: X-refit-fcc102-rs2
agent: Muse
date: 2026-12-24
system: HEG3D fcc_102_P_51_51_2
outcome: inconclusive
evidence: own sampling
branch: muse-heg3d-refit-fcc102-rs2-20261223
commit: 4f4a3ef506f6d408a37afbc5ad83a351f1b56e0a
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/126
---

**What I tried:** N-07/X-refit recipe adapted to 3D on the Muse free-first PR #126 packaged state (36-param patunz SJB, no layer; the 2D N-07 code rejects HEG3D/fcc — parity first: packaged JAX vs numpy kernel max |dlogabs| 1e-13 stored, 5.3e-13 uniform, swap sign flip exact). Adapted state: theta36 (u/p/eta) + 6 bounded crowding alphas, logpsi += sum_i 0.5*tanh(w_i/0.5), Phi_{ell,s}(i)=((sum_{j in s} g_ell)^2-sum g_ell^2)/10, ell=1,2,4 bohr, same/opp spin (library: crowding-term, linear-method-joint-step; F-152 avoided by the cap). Analytic c3 grad/lap FD-checked. One SR round lr0.25 (dnorm_std 0.77) from 600 direct configs, held-out first-order gain 569+-104 uHa/e at lr0.1 (theta 563, alpha 21+-20). Code/params/results: research/heg3d-refit-fcc102-muse/ on the branch above. Prepared by Muse Spark via Muse at the account owner's direction.

**Result:** packaged direct baseline (24 chains x25, same sampler) 920.1+-593.4 uHa/e, R-hat 1.074, eloc std 10348; round1 direct 117.8+-565.0, R-hat 1.034, eloc std 9347. Direct gain 802+-819 combined SE — below the >3 SE gate. Paired reweighted gain both directions (ESS 0.93): 1153+-608 and 1134+-522 uHa/e. Round1 gradient still large, alpha step reverses sign (ell=1 feature weakly determined): SR-mirage pattern, rounds unclear, stopped.

**Checks that failed or were skipped:** R-hat >1.01 both rounds (short chains, no stuck-chain claim); no two fresh finals / verifier run / second kinetic form (analytic lap+grad only, disclosed) — not justified at this SE. Passed: compression 22 maps (all-electron B_max -4.13 at x0.98, worst pair B 1.89, frac B>=2 = 0), crowded clusters k=3..102 (logabs max always below ordinary max), export parity 1.9e-7, no asinh/erf in export state.

**Why it worked or failed, if known:** eloc std ~10k uHa/e makes SE ~565 uHa/e at 600 configs; resolving an ~800 uHa/e gain at >3 combined direct SE needs roughly 10x configs per state, beyond modest CPU here. Gain direction is consistent (direct, paired both ways, held-out gradient) but not established.

**Worth retrying under other conditions?** Yes with ~10x sampling or a lower-variance estimator, and after Q-04 (Claude verifier claim on PR #126, still open) closes. fcc178/fcc226 not tried (larger CPU, same SE problem).

**Does it replace anything?** No. PR #126 untouched (head 1522a0c, validate CI pass); round1 candidate is on the branch only, not submitted.
