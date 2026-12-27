# X-hubbard-square64-22-4-postwarning-muse — FAILED (measured, above bar)

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.
Cell: Hubbard/square_64_P_22_4 (8x8, 22+22, U=4, periodic).
Bar: Ole #106 -1.18580807 ± 0.00000744 /site (full pair). Listed -1.185136(18).
Owner post-warning approval verbatim: "Yes, go ahead processing and running that
cloned Hubbard code anyway (@88aecb7 build/train/measure + response fits @cb3a6b4)".
Claim commit d07b1e1 on research-index. Snapshot research-stable 2.6.2
(9d3ac17), upstream verifier v1.14.3 (83528b6).

## Outcome
FAILED: best state measured by unmodified upstream verifier, reduced tiered
8192 samples, seed 2026122764: **-1.18489948 ± 0.00008496 /site**, status warn
(ess/tails), qualified True, beats_qmbl_bar False. That is ~909 µ/site above
#106 (~10.7 sigma). No PR opened; #106 untouched. logpsi-check pass
(max_abs_dphase 0.0). Sandbox off disclosed (QMBL_CHILD_SANDBOX=0, own code;
unshare unavailable on this VM). Lattice burn-in caveat: upstream pin may
shorten warm-up; scorecard reports burn-in 256/256 sweeps, 0.2 min.

## Recipe executed
Cloned jjoshua2/open-problems branch claude/project-thread-zi246i @88aecb7
sparse (research/hubbard-backflow, research/hubbard-paired-response);
response lfit.py/fit.py/resp.* /feats.py/norm.py extracted from cb3a6b4
(research/hubbard-response absent at HEAD); pairscan.py/pairfit.py from
1b04db42. Built hubbf/pbf/tbf/cbf/ppf/prf + libresp.so in a fresh venv
(numpy 2.5.5, scipy 1.18.1; system numpy lacks OpenBLAS wheel lib).

Starts fabricated (make_starts.py): cbf Geo(8,8), N=44, mean-field Phi by
momentum, tables borrowed from packaged siblings 8x8_25_4 / 8x8_28_4.
Note 22/spin is NOT a free-fermion closed shell (closed at 21 and 25).
Own-sampler screens (64 chains): closed m=0 -1.1163±27; checkerboard
m=0.3 -1.18398±80; m=0.4 -1.18173±66; stripe walls m=0.3 V=0.1
-1.18262±72 (all x1e-4 errors). Table blend alpha=0.5 screen -1.18486±57
did not survive training/conversion (-1.18326±43) — fluctuation.

Training (pairtrain, channel d, field 0.03, reg 0.1):
- stripe, 128 chains x8, it20 checkpoint psi0: own -1.183408±334 µ/site.
  Continued 256 chains lr0.5 shift0.003 to it40: last10 -1.18384.
- checkerboard m=0.3, 128x8 to it20: last10 -1.18395.

Response fits:
- stripe psi0: pfeat 20x128, pfitsave reg0.3 CV gain -781±210 µ/site;
  direct own measure fit1 -1.184953±218.
- second response (pfeat2/prefit, ch=NM iso=False pos=True reg0.3):
  fit2 own -1.184780±244; packaged state.npz sha256
  d16cf31d83903e1b244ce2ccff56bbe40e6fe5f3d67e649a8f56e83763415edb;
  verifier score above on this package.
- checkerboard fit: own -1.184729±229.
- it40 psi0 response: CV gain -1384±467, direct own -1.184609±296
  (CV overestimated; worse than fit2).

## Interpretation / retry
Sibling recipe (conditioned backflow + two-body response) plateaus
psi0 ~-1.1835..-1.1839 and response adds ~800-1400 µ/site, landing
~900 µ/site short of #106 — same shape as 25+25 U4 missing #105 by
421 µ/site. Closing the gap likely needs a better psi0 (longer/larger
training uncontended, different order parameter, or joint retraining
including response), not more response rounds. Local artifacts:
~/workspace/qmbl-hubbard64-22-4-muse/run/ (fit2.npz, package_fit2/,
score_fit2.json, train logs). Heavy multi-lane contention throughout
(load up to ~10, ~1.5 shared CPUs).
