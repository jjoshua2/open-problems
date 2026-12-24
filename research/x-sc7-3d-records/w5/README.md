# Checkpoint 5 (2026-12-24 08:30 EST, Hubbard): SVD-truncated SR with reweighting line search

Energies in microhartree per electron. Listed sc_7_P_7_0 (research-index/data/untried.csv, Ha/e): rs 1 1.1203575(3.5), rs 2 0.110850(1), rs 5 -0.0664225(0.5), rs 10 -0.0531436(0.25). rival_prs empty.
Note: claims/X-ring-shares-dense-3d.md (Claude) reports own sampling 1.1203491(19) Ha/e for polarized 7 electrons at rs 1, below the listed value, and asks that the 7-electron entries at rs 1 to 10 be left to that item.

## SR fix (train4.py)
- fs dropped (frozen at 0); standardized S eigenmodes with eig < 1e-3 eig_max dropped; SR solved in the kept subspace with damp 0.03.
- Correlated reweighting line search on the same batch: scales 1, 0.5, 0.25 (plus 0.125 ... 0.007 if none passes), accept only if ESS > 0.5 and reweighted E < E0 - 0.25 se; otherwise no move.
- Raw SR step rescaled so q <= QCAP 0.2 before the line search (the raw step has q 3-4).
- Problem found: with fv/ft started at 1e-3 the 3-body terms are quadratic, so std(O) is ~1e-4 and the SR step moves fv/ft by up to 8400. Every line-search scale down to 0.007 had ESS <= 0.011 (s10.log of the first attempt is not kept; rounds printed E -52,607, -52,392, -52,331, all rejected). Freezing the 3-body part, the remaining direction lowered the reweighted energy (dbg6.py: scale 0.03 gave -53,055). So the runs below kept 3-body frozen (fv = ft = f0 = 0).
- The four parallel training jobs stopped after 1-3 rounds when their shell ended (not finished).

## Training-batch energies (3-body frozen)
- rs 10 from checkpoint-3 K=112 (ck/start10_112.npz): -52,607.3 +- 123.9 -> -53,072.8 +- 54.0 -> -53,118.6 +- 31.7; round 3 rejected all scales.
- rs 5 from rs 10 Jastrow + ci_rs5 (208 dets, 12 shells): -65,974.6 +- 210.2, accepted 0.5.
- rs 2 from rs 10 Jastrow + ci_rs2 (244 dets): 114,802.2 -> 115,664.1 -> 115,277.4 (listed 110,850).
- rs 1 from rs 10 Jastrow + ci_rs1 (244 dets): 1,137,149.4 +- 5,116.5, accepted 0.5 (listed 1,120,357.5).

## Independent VMC (vmc5.py, pol7c exact Ewald)
- rs 10, ck5/s10.npz after 3 rounds: -53,110.48 +- 16.43 (3840 samples, seed 101), split R-hat 1.003, sd 1041. Listed -53,143.6: above by 33.1 uHa/e (2.0 SE). Checkpoint-3 K=112 was -53,033.7 +- 44.0, so about 77 uHa/e gained.
- rs 5, 2, 1: independent VMC not finished (launch was cut off).

No cell is below its listed value, so no crowding check, packaged state, logpsi-check or verifier run.

## Next
Finish independent VMC for rs 5, 2, 1 (snap/*.npz); continue SR at rs 5, 2, 1 (checkpoints keep walkers and RNG, resume with MORE=1); add 3-body with a per-parameter cap on fv/ft (PCAP env exists) or start fv/ft larger.
