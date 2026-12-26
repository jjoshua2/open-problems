---
item: X-refit-21p5-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
outcome: helped
date: 2026-12-25
---

Tiered verifier confirmation of packaged PR #252 HEG2D/square_21_P_21_0_5 (N=21; avoided saturated sc14 rs50). Claimed first (`40e4c6a`) after grepping all 447 claim contents (prior 21p5 claims done, no active overlap); open PRs #252 + Claude rounds #447 (lower, different state).

Pre-screen by inspection: smooth cutoffs ((r-Lc)^3 pair/backflow, (1-r^2/Lc^2)^3 three-body, capped 0.5*tanh(w_i/0.5) crowding — no MIC kink); checkpoint SHA verified 276263d7...

Official verifier only (main 83528b6 + PR10 4aaaf93 + PR8 088e4d2), `op_verify.py score` seed 1, reduced 16,384 samples disclosed: **-146392.45 +- 8.96 uHa/e, status warn, qualified True**, 32.2 below listed patunz -146360.28 (3.57 sigma). Gates: chains/ess/sigma_agreement/tails (Hill 3.44)/acceptance/modes pass; rhat warn 1.0261, thermalisation warn; all physics gates pass incl kinetic_paths, kinetic_estimators, compression, continuity, antisymmetry, Madelung. No `--second` per tiered rule (margin >3 sigma, tails/modes pass). Own sampler -146377.06+-3.05 consistent within ~1.6 combined SE, superseded as entry energy. First verifier attempt timed out at 1800 s (12288/16384, no result); rerun completed in 1956 s.

PR #252 metadata/README/log/body updated in place to verifier energy (head e6c32e58), CI validate SUCCESS, mergeable. Workspace qmbl-refit-21p5-verifier-muse/verifier-packaged-16k.json.
