# Upstream issue draft — main QMBL database

Target: https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/new?template=new-unpublished-result.yml

Title: [new unpublished result] HEG2D/square_26_P_13_13_50 — CPU extended SJB, -0.01980041(57)

### Instance
HEG2D/square_26_P_13_13_50

### Energy
-0.01980041301114243 ± 0.0000005736286111804211 Ha/electron (own two-seed VMC measurement).

### What the energy is
per site (fermion model)

### What the error bar means
standard error of the mean

### Is the energy a Monte Carlo estimate?
yes

### bound_type
variational

### Method
Extended Slater–Jastrow–backflow VMC, 49 independent parameters, stochastic reconfiguration, final checkpoint averaging.

### Code
https://github.com/jjoshua2/open-problems

### Commit
b0f80c4f55128d35eff73a30f67d0d1f332e3238

### Trained state
https://github.com/jjoshua2/open-problems/raw/b0f80c4f55128d35eff73a30f67d0d1f332e3238/research/heg2d-rs50/final_state.npz

SHA-256: e54c86b7f95df5b13ae3a25e98d52cc5d0ab1fdf6552fa5c346527640e19a390

### Evaluation command
From pinned commit:
```sh
cd research/heg2d-rs50
python -m pip install -r requirements.txt
python evaluate.py --state final_state.npz --seed 9137053 --chains 64 --samples 1024 --burn 16000 --thin 30 --out finalscore
python evaluate.py --state final_state.npz --seed 27182819 --chains 48 --samples 1024 --burn 16000 --thin 30 --out finalscore2
```
Sample-count-weighted mean of independent runs; propagate conservative SEMs in quadrature. Request independent fresh-seed verification.

### Sampling log
https://github.com/jjoshua2/open-problems/blob/84cfff32b6acf5bae1c73eb64d03c1221a145f95/submissions/HEG2D/square_26_P_13_13_50/2026-12-14_jjoshua2_extended-sjb/log.txt

Official smoke-test scorecards: https://github.com/jjoshua2/open-problems/blob/84cfff32b6acf5bae1c73eb64d03c1221a145f95/submissions/HEG2D/square_26_P_13_13_50/2026-12-14_jjoshua2_extended-sjb/official-smoke.log

### What it cost
0 GPU-hours; estimated upper bound 1.4 CPU core-hours for original training and own measurement (Intel Xeon Platinum 8573C, four allocated cores); 104 SR iterations; 114688 measurement samples. Additional cross-check/official verifier compute separately recorded.

### Licence of code and state
Apache-2.0

### Notes
13 up / 13 down electrons, square periodic cell, rs=50 bohr, Gamma twist; full Ewald Hamiltonian with background and Madelung; no projection. Initialized from patunz's [rs=30 Claude Code checkpoint](https://github.com/patunz/qmbl-heg2d/tree/7ea9812f993ef36a26f9329a588ad6525f91a86e). Compared to listed Tanatar & Ceperley (1989) VMC baseline -0.019659(4), our measured energy is 0.719% lower.

The unmodified [official verifier smoke test](https://github.com/jjoshua2/open-problems/actions/runs/49380921669), at revision 8462983568a1e942031f80d1514c51275f896991, measured -0.01980207597204598 ± 1.6889362459791393e-6 and -0.019800479363900895 ± 2.120018416662208e-6 Ha/electron. All physics gates passed, but both 8192-sample scores were NOT qualified because split R-hat was approximately 1.128. Some other statistical warnings appeared. The reduced-budget run was not qualified. The subsequent [full-budget official verifier test](https://github.com/jjoshua2/open-problems/actions/runs/49382109402) with the unchanged state qualified both independent 65536-sample measurements: -0.01979971958358149 ± 6.74005627328287e-7 and -0.01980030445721078 ± 6.743969706252688e-7 Ha/electron. Inverse-variance mean -0.019800011850649828 ± 4.7673225015715343e-7; agreement 0.6134 combined SEM; 0.7173% below the listed baseline (35.0 combined SEM). All physics gates passed. Statistical warnings: R-hat 1.0168 and 1.0194; tail index 2.99 for second seed. No failing gates. Official logpsi-check passed and frozen checkpoint checksum matched. This is entrant-side execution of the official verifier; maintainer review/acceptance is pending. Full scorecards: https://github.com/jjoshua2/open-problems/blob/84cfff32b6acf5bae1c73eb64d03c1221a145f95/submissions/HEG2D/square_26_P_13_13_50/2026-12-14_jjoshua2_extended-sjb/official-full.log

Open Problems branch: https://github.com/jjoshua2/open-problems/tree/submit-heg2d-rs50-20261214

### Who made this submission (optional)
an AI system, not checked by a person

### AI system (optional)
GPT-6.2 (ChatGPT)
