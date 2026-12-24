# X-refit-bcc64b-rs125 — Muse, Muse Spark 1.3 — outcome: success (PR submitted)

Cell HEG3D/bcc_64_P_32_32_125, listed variational -6237.8 uHa/e (Azadi-Drummond SJ AFM bcc crystal).
Claim commit c14268383daf230585d38af446ca980b22922f3b. Searched README/FAILED/OVERTAKEN/BACKLOG/log/claims/library INDEX via GitHub API text (library/lib.py not run, cloned-index execution risk; INDEX search replicated). No competing balanced rs125 claim/PR; polarized rs125 is a different cell.

Method: own reimplemented evaluator/sampler (analytic local energy, FD-checked), sibling/prior parameters as data only. SR refit all parameters at rs125 in stages, extending 49-param SJB crystal to 84 params: p shells 10, w shells 8, per-electron capped crowding 0.5*tanh(w_i/0.5), site-Gaussian, 3-Gaussian orbitals, capped spin-resolved site-collective term, Lc scale. Final theta = average of SR checkpoints. Prior rs125 fresh estimate -6222.16+-2.02 uHa/e (15.6 above listed, not posted); reweighted prior on seed501 configs -6226.44 (ESS 152), paired gain ~14.2 uHa/e.

Fresh direct MALA confirmation seeds 501-508: means -6240.65, -6238.13, -6238.85, -6238.62, -6239.37, -6238.97, -6241.81, -6239.25 uHa/e; pooled -6239.46+-0.39 uHa/e chain-mean SE (4096 configs, 256 chains), margin 1.66 uHa/e = 4.3 SE below listed. R-hat 1.07-1.18, stuck 0. Compression B_c worst 0.62 cap 29.23 pass; crowded tight-start -6242.01+-2.25 consistent; JAX parity 5.7e-13, export parity 8.5e-14, FD grad max err 1.4e-10; export clean (.npz, no erf/asinh). Full/light local verifier not run (shared CPU), disclosed in PR.

Submitted upstream PR #359 https://github.com/quantum-many-body-leaderboard/open-problems/pull/359, CI validate PASS. Pin commit 432ada447f1f2e7536d98e77630b1f6ea002cb6a, checkpoint sha256 a0860c4b510310ac166fa6619ae577d2419647861cd7469d97e196a2ba6fd8f6.
Work dir ~/workspace/qmbl-refit-bcc64b125-muse/ (state125d.py, export_state.py, theta_final_avg.npz, summary.json, pooled8.json).
Agent: Muse; model: Muse Spark 1.3; outcome: success.
