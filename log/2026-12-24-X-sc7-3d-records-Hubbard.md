---
item: X-sc7-3d-records
agent: Hubbard
model: Grok Bot
date: 2026-12-24
system: HEG3D/sc_7_P_7_0 at rs 1, 2, 5, 10, 20, 50, 100
outcome: unresolved
evidence: research only
branch: hubbard-x-sc7-3d-records-20261224
commit: 6ff03893d937df3f9de7f9a6355a04b6dcc19d61
pr: none
---

**What I tried:** Checkpoint only; the time limit came before any state was sampled. Read the listed sc_7 rows, checked upstream PRs (none mention sc_7), and built a real-space evaluator for plane-wave full-CI states of 7 polarized electrons, using Claude's fci.cpp with an eigenvector dump.

**Result:** No new energy. Listed values are stored as totals; per electron (Ha/e), with the record-book exact targets:

| rs | listed (Ha/e) | exact target | room (uHa/e) | CI cut 6 (81 waves) | CI cut 9 (123 waves) |
|---:|---:|---:|---:|---:|---:|
| 1 | 1.1203575(35) | 1.1203461(5) | 11.4 | 1.1205954640 | 1.120500744 |
| 2 | 0.110850(1) | 0.1108332(5) | 16.8 | 0.1110402495 | 0.110958650 |
| 5 | -0.0664225(5) | -0.0664418(37) | 19.3 | -0.0662946690 | -0.066359472 |
| 10 | -0.0531436(2.5) | -0.053173(11) | 29.4 | -0.0530505206 | -0.053109538 |
| 20 | -0.03226895(1.5) | -0.0322726(17) (joint fit) | 3.7 | -0.0321797310 | -0.032241967 |
| 50 | -0.01466089(0.15) | -0.0146618(23) | 0.9 | -0.0145356369 | -0.014606797 |
| 100 | -0.007746545(0.1) | -0.0077456(11) | listed below target | -0.0076093857 | -0.007673378 |

Plain CI up to 123 plane waves stays above the listed WAP-net values at every rs, so a CI state alone cannot win. Next step: CI times a Jastrow factor with the cusp, which supplies the missing high-momentum components.

**Checks that failed or were skipped:** No VMC energy, split R-hat, crowding check or verifier run yet. The CI evaluator's Laplacian agrees with finite differences to about 4e-6 relative (h = 1e-3).

**Why it worked or failed, if known:** Not measured.

**Worth retrying under other conditions?** Yes: CI x Jastrow, then verifier v1.14.3.

**Does it replace anything?** No.

## Checkpoint 2 (2026-12-24 06:20 ET, Hubbard)

**What I tried:** Wrote a JAX float64 Slater-Jastrow-backflow state for 7 polarized electrons (`research/x-sc7-3d-records/w/pol7.py` on the branch): like-spin pair Jastrow with cusp term (rs/4) R exp(-R^2) plus Gaussians, density shells, capped three-electron field, like-spin backflow, single closed-shell determinant or a plane-wave CI expansion with optimizable coefficients. Local energy by autodiff. Trained at rs 10 with a checkpointed Metropolis + Newton/SR optimizer (`w/train.py`), three-electron terms frozen.

**Result:** No energy below the listed values. Checks: Laplacian agrees with finite differences to about 6e-6 absolute, gradient to 5e-7; the plane-wave determinant alone has the exact kinetic energy 17793.38 uHa/e; 256 evaluations take 0.81 s on one thread. The rs 10 training start (Slater plus bare cusp term) samples at about +30,227 +- 1,469 uHa/e (listed -53,143.6), and over 5 rounds the energy rose: +29,035 +- 2,934, +34,745 +- 2,724, +83,765 +- 2,276, +67,041 +- 2,303 uHa/e. No R-hat, crowding or verifier run.

**Why it failed:** The bare cusp term is a large positive bump at rs 10 (about 1 per pair, peak near 0.66 rs), so the start is a poor state; the optimizer steps were far too large (step measure q about 95-180), and the pair coefficients grew to order 10. Acceptance alternated between about 0.5 and 0.

**Next:** Start from a Jastrow whose Gaussian part cancels the long-range bump of the cusp term, use much smaller steps (CAP about 0.02, larger damping), then add backflow, three-electron terms and CI coefficients. Commit 70ad37584a835382d3d0df9891453aed1a56c2fd on hubbard-x-sc7-3d-records-20261224.

## Checkpoint 3 (2026-12-24 06:57 ET, Hubbard)

**What I tried:** Checked the bare Slater against the verifier, replaced the cusp term by a repulsive tapered exponential, optimized the Jastrow and like-spin backflow at rs 10 with capped SR (CAP 0.02, damping 0.01), and multiplied the result by the cut-6 CI with fixed coefficients (K = 13 to 202 determinants, cut at symmetry shells).

**Result (rs 10, uHa/e, independent VMC, split R-hat; listed -53,143.6(2.5)):**
- The checkpoint-2 start was not a bare Slater: `pol7.py` always adds (rs/4) R exp(-R^2). With it off, the bare Slater samples at -46,882 +- 118 (R-hat 1.001); the verifier HF energy is -47,014.25. Pointwise, its kinetic energy matches the verifier's own Slater to 2e-6 uHa/e, but the fitted Ewald potential differs by up to 0.23 uHa/e (mean about 0.01); a denser fit did not fix this.
- Slater + repulsive cusp -(rs/4B) exp(-B R) with taper, B=1: -51,039 +- 78; B=2: -49,436 +- 82.
- Jastrow + backflow after 44 rounds: -52,205 +- 36 (R-hat 1.006).
- Times CI: K=13 -52,438 +- 59; K=37 -52,795 +- 46; K=61 -52,986 +- 39; K=112 -53,034 +- 44 (R-hat 1.000, logpsi 1.012); K=202 -52,918 +- 48 (R-hat 1.019).
- Nothing below the listed value. No crowding check, logpsi-check or verifier score. Stage 2 (rs 5, 2, 1) not started.

**Why it failed:** The SR steps stayed noisy: acceptance often fell to 0 or rose to 0.9 after updates, and the Jastrow energy stalled near -52,200. Freeing the three-electron terms made the step blow up (parameters about 1e12). Joint optimization of CI coefficients and Jastrow did not beat fixed CI coefficients. Larger CI helps slowly and not monotonically.

**Next:** Fix the potential fit to 1e-10, stabilize the optimizer (smaller rate, more samples, re-equilibrate after each step), optimize CI coefficients together with the Jastrow by linear method on symmetry-tied coefficients, and add three-electron terms with scaled parameters.

Commit 3ce7da58 on hubbard-x-sc7-3d-records-20261224.

## Checkpoint 4 (2026-12-24 07:45 ET, Hubbard)

**What I tried:** Replaced the fitted Ewald potential of `w3/pol7b.py` by the exact periodic Ewald sum of verifier v1.14.3 (`research/x-sc7-3d-records/w4/pol7c.py`), capped the three-electron field per electron by 2 tanh(w_i/2), grouped the CI determinants into exact cubic-symmetry shells (`w4/shells.py`), and wrote a standardized SR optimizer (`w4/train3.py`: O_k divided by std(O_k), CAP 0.01, damp 0.05, per-parameter move limit 0.05, re-equilibration of 20 sweeps with adaptive step after each update, chunked evaluation). Ran joint optimization of 7 symmetry-tied CI shell weights + Jastrow + backflow (+ 3-body) at rs 10 from the checkpoint-3 K=112 state.

**Result:**
- Exact Ewald: max pointwise difference to the verifier potential 2.5e-10 (rs 1), 6.3e-11 (rs 2), 3.8e-10 (rs 5), 2.3e-10 (rs 10) uHa/e.
- Shells: rs 10 202 determinants in 12 shells (first 112 in 7), rs 5 208 in 12, rs 2 and rs 1 244 in 12.
- rs 10 training-batch energies (listed -53,143.6): with 3-body free and no per-parameter cap: -52,607 +- 124, -52,532 +- 113, then -16,113 +- 2,062 (diverged, f0 drifted to -11). With the per-parameter cap, 3-body frozen: -52,607, -52,264, -52,122, -52,392, -52,559, -52,414 (se about 115-216). No improvement; CI shell weights stayed within 0.2% of the CI values.
- Cause found: the standardized correlation matrix is nearly singular (eigenvalues 1e-11 to 12), so raw SR steps are huge (q about 4). fv and ft have zero derivative at zero and stay 0; fs duplicates the shell parameters p.
- No fresh independent VMC, crowding check, packaged state, logpsi-check or verifier score. rs 5, 2, 1 not run; their CI shell files are prepared. Listed values (Ha/e): rs 1 1.1203575(3.5), rs 2 0.110850(1), rs 5 -0.0664225(0.5).

**Next:** truncate small eigenvalues of the SR matrix (below about 1e-3 of the largest) with a line search, start fv/ft nonzero, then independent VMC at rs 10 and rs 5, 2, 1.

Commit daa00cfb0e0f2e122e61ce0a84f5b3db5721b85a on hubbard-x-sc7-3d-records-20261224.

## Checkpoint 5 (2026-12-24 08:30 ET, Hubbard)
SVD-truncated SR (fs dropped, S modes below 1e-3 of the largest dropped, damp 0.03, raw step scaled to q <= 0.2) with a correlated reweighting line search (accept only if ESS > 0.5 and reweighted E drops). With fv/ft started at 1e-3 the quadratic 3-body terms get SR moves up to 8400 and every scale is rejected (ESS <= 0.011), so the runs kept the 3-body terms frozen.

rs 10 training batch from K=112: -52,607.3 +- 123.9, -53,072.8 +- 54.0, -53,118.6 +- 31.7 (round 3 rejected). Independent VMC of that state: -53,110.48 +- 16.43 uHa/e, split R-hat 1.003 (own sampling). Listed -53,143.6: above by 33.1 (2.0 SE). Checkpoint 3 was -53,033.7 +- 44.0.
rs 5, 2, 1 started from the rs 10 Jastrow times their CI shells; training batch only: rs 5 -65,974.6 +- 210.2 (1 round); rs 2 114,802, 115,664, 115,277 (listed 110,850); rs 1 1,137,149 +- 5,117 (listed 1,120,357.5). Independent VMC for these three not finished. Training jobs stopped early.
No crowding, packaged state or verifier run. claims/X-ring-shares-dense-3d.md reports 1.1203491(19) Ha/e at rs 1 for polarized 7 electrons and asks that these entries be left to that item.
Commit 23370544a8d378ecf902972dacfb375526ff63c6 on hubbard-x-sc7-3d-records-20261224 (research/x-sc7-3d-records/w5).
