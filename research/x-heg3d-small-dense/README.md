# X-heg3d-small-dense-sweep — checkpoint 2026-12-26 20:06 EST (Hubbard, Grok Bot)

Research only. No upstream PR. Branch hubbard-x-heg3d-small-dense-20261226 off upstream/main 95a3d91b2.
Claim: research-index claims/X-heg3d-small-dense-sweep.md (commit 1665d9e4c).
Verifier pin planned: research-stable 2.4 4f7505e76178. No verify.py probe/score run yet (no candidate below listed so far).

## Prior work (rows are not untouched)
- sc_7 rs20: Muse PR #400 withdrawn (MIC kink). Smooth-cutoff refit ~ -32140 uHa/e, above listed -32268.95.
- sc_7 rs50: Muse refits failed (verifier -14563.12+-4.85 uHa/e). Room to exact ~0.9 uHa/e.
- sc_7 rs100: Muse PR #402 withdrawn (MIC kink); smooth/enhanced refits failed (-7716.23, -7717.24 uHa/e).
- sc_14 rs10: already beaten by our open upstream PR #456, -0.0552774+-0.0000024 Ha/e (listed -0.0552126).
- rect36 rs5: reserved by open claims/X-effort-trial.md; Claude effort-trial log 2026-12-26 own sampling down to -0.075876(10) vs listed -0.07562667, no verifier run. Not touched here.
- rect36 rs10: no prior claim/log found.

## Route used for sc_7 / sc_14
Claude's smooth periodic pair-amplitude C++ engine (research/gas-pair-amplitude from fork/claude/project-thread-lvyxf2): pair functions, backflow, pair motion, three-electron terms, all Fourier/periodic (no MIC kink).
Copied code is not committed; regenerate with:
  git checkout fork/claude/project-thread-lvyxf2 -- research/gas-pair-amplitude qmbl-heg3d-pair-amplitude
  cd research/gas-pair-amplitude/engine && g++ -O3 -march=native -ffast-math -fopenmp -std=c++17 energy.cpp -o energy (same for train)
Engine ranges used: narrow "40 40 12 12 6 0" (sc7), wide "80 80 12 12 8 0".

## sc_7 polarized, own engine VMC, 200,000 samples per seed (Ha/e)

| row | listed | narrow trained, seed 1 | seed 2 | vs listed |
|---|---:|---:|---:|---:|
| sc_7_P_7_0_20 | -0.03226895 | -0.0322635(6) | -0.0322654(6) | ~+4.5 uHa/e above |
| sc_7_P_7_0_50 | -0.01466089 | -0.0146544(3) | -0.0146551(3) | ~+6.1 uHa/e above |
| sc_7_P_7_0_100 | -0.007746545 | -0.0077422(2) | -0.0077421(2) | ~+4.4 uHa/e above |

Starts: rs20 theory (derive.py) -0.0320847(94) at 20k; rs50/rs100 theory gives NaN, so scaled from rs20 theory by (rs/20)^0.7: -0.0145198(39), -0.0076195(16).
Training: 4 Newton iterations, 36,000 samples, terms U,Y,S,T,3v,3a. Logs runs/sc7p_rs*_t.log, states runs/sc7p_rs*_t.txt.

Wide basis (290 parameters), trained 5 iterations. Training-batch final lines are noisy (rs20 -0.0322872(229), rs50 -0.0146670(125), rs100 -0.0077426(88)) and are NOT results.
Independent 200k check relaunched in background: runs/wide_indep.sh -> runs/indep_sc7_wide.txt. Partial earlier run: wide rs20 seed 1 -0.0322643(7), above listed.

No candidate is >3 SE below listed, so no crowded-start checks and no research-stable 2.4 probe/score.

## sc_14_P_7_7_10
Own engine, 20,000 samples, seed 1:
- theory start: -0.0550680(116)
- trained sc14_rs10.txt: -0.0552510(49)
- motion state sc14_rs10_motion.txt (Claude, the #456 family): -0.0552850(30)
Listed -0.0552126; #456 reports -0.0552774(24). The motion state matches #456 within errors; nothing new below #456. No training done here.

## rect-3x3x2_36
New JAX state research/x-heg3d-small-dense/rect_sjb.py (periodic tau pair functions, smooth cutoff cusp, like/unlike Gaussian and cosine shells, backflow, per-electron 2 tanh(w/2) three-body cap; 18th orbital = one of the 8 degenerate open-shell plane waves).
Sampler rect_vmc.py. rs10 start (cusp on, all other parameters zero), 32 chains x 6 draws = 192 samples, seed 1, short burn:
  Laplacian estimator -0.037548(735) Ha/e, gradient estimator -0.038944(980); listed -0.05373964. HF (verifier) -0.036683.
Not trained. Laplacian evaluation ~0.23-0.3 s per configuration, so training needs the cheaper route or fewer samples.
rs5 not touched (effort-trial reservation).

## Resume
1. Read runs/indep_sc7_wide.txt (background job) and decide whether wide sc7 states beat listed.
2. If sc7 stays ~4-6 uHa/e above listed, try like-spin excitations / CI times Jastrow, or accept failure.
3. Train rect rs10 (rect_sjb.py) with SR; leave rs5 until X-effort-trial closes.
4. Crowded 0.3/0.15 checks and flock /tmp/op_verify.lock verify.py probe + score only for candidates >3 SE below listed.
