# Small fully polarized cubic HEG, C36 determinant and selected-CI extension (negative record test)

Attempted HEG3D/sc_7_P_7_0_{1,2,5,10,20,50,100}, 7 up, 0 down, periodic Gamma simple cubic. Official listed variational reference for rs1 (WAP-net n_d=8) is 1.1203575±.0000035 Ha/e; rs2 0.11085±.000001 Ha/e. Reference data: [official rs1](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/blob/main/data/HEG3D/sc_7_P_7_0_1.json), [official rs2](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/blob/main/data/HEG3D/sc_7_P_7_0_2.json). Research index marked targets untouched. No official fcc54 alternate density exists; the prior fcc54 rs2 certificate is distinct.

The C36 plane-wave basis (925 single-spin orbitals) gives 8290 reference+double determinants. A fixed two-density connected-residual ranking used largest 200 parent amplitudes from rs1 and rs2 CID, 1,074,621 candidates, ranked by maximum squared connected residual over the two densities divided by kinetic gap. Added nested +5000 and +15000 selected higher-excitation determinants. Same plane-wave basis and fixed spin/momentum sector. Complete projected sparse matrix built and lowest Ritz eigenvalue solved. All values below numerical exploratory Ritz energies, not rigorously exact certificates.

| r_s | C36 CID | +5000 selected | +15000 selected | Listed |
|---:|---:|---:|---:|---:|
| 1 | 1.120490781747323 | 1.1203646240356442 | 1.1203552644450279 | 1.1203575 |
| 2 | .11124257339188731 | .11088630777427938 | .11085827578452401 | .11085 |
| 5 | -.06536340405082514 | -.06622945018749064 | -.06631372217969782 | -.0664225 |
| 10 | -.051660670226332576 | -.052708081420844634 | -.05283722429311723 | -.0531436 |
| 20 | -.030738726964731254 | -.03161565650236347 | -.03174894863784928 | -.03226895 |
| 50 | -.013511588881224362 | -.01399944619364199 | -.014088216325036575 | -.01466089 |
| 100 | see ritz36.log | -.007236254598201505 | -.00728981322797412 | -.007746545 |

At rs1, 2.236 microhartree/e below listed mean but only 0.639 reported standard errors, not meeting 2SE. Need 4.765 microhartree/e further decrease to clear. At rs2 still 8.276 microhartree/e above listed central value, requiring >10.276 microhartree/e further decrease. No record submitted or certified; results retained as negative test.

Algorithm and reproduction: build_polar.cpp, ritz_polar.py, parent_rs1.txt/parent_rs2.txt, build_selected_polar.cpp (+5000), build_selected15000.cpp (+15000), extras_5000.txt and extras_polar.txt, corresponding build/Ritz logs. For a further experiment, re-rank connected residuals from the improved selected state rather than simply extend the original parent ranking: initial ranking produced 126.2 microhartree benefit at +5000 and only 9.36 more at +15000 for rs1. Adaptive ranking should select previously missed triples/quads and more high-order couplings if needed. A larger C cutoff is another possible but expensive direction; for polarized gas the parallel-spin cusp should converge more rapidly than opposite-spin cusp.

## Adaptive residual follow-up (+5000 additional)

After the +15000 run, regenerated rs1 and rs2 selected eigenvectors (parent_adapt_rs1.txt, parent_adapt_rs2.txt). From each updated vector pair choose the combined top200 original CID parents and top200 selected parents by maximum absolute normalized amplitude. Sum connected residual contributions from those 400 parents and exclude all existing 23,290 determinants. Rank 2,105,984 new outside candidates by max squared residual over rs1/2 divided by kinetic gap, retain 5000, append as a separate sorted block (extras_adapt5000.txt). The 28,290-determinant matrix has 4,662,122 nonzeros, symmetric. Replay code build_adapt.cpp, ritz_adapt.py; adapt_build.log and adapt_ritz.log.

| r_s | +15000 selected Ritz | +5000 adaptive Ritz | Incremental gain (µHa/e) | Listed comparison |
|---:|---:|---:|---:|---|
| 1 | 1.1203552644450279 | 1.1203542139203178 | 1.050525 | 3.2861 µHa below listed; 0.939 SE |
| 2 | .11085827578452401 | .11085485603717005 | 3.419747 | 4.8560 µHa above listed |

No record clears the 2SE threshold; no exact certificate or submission. Residual norms per electron 1.6964e-10 and 6.5921e-11 Ha, respectively. The adaptive iteration cured some residual missed correlation but gain is diminishing. Remaining rs1 margin to 2SE threshold ~3.714 µHa/e. A physically useful alternative next experiment is greater momentum cutoff to address parallel-spin cusp tail, while retaining this fixed selected correlation subspace. Do not treat preliminary Ritz scores as exact upper enclosures until independently contracted.
