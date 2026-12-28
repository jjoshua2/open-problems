# Who holds the best values, with paper and code

Made by `python3 library/leaderboard.py` from the official list of open problems at commit `b9c04d4` (2026-12-28). Don't edit it by hand.

Each number counts the open cells where that paper has the best value of its kind. **Variational** values are the ones an entry has to beat. Projected, extrapolated and approximate values can lie below the true energy. "uses" means that the paper names the library, not that its own scripts are public. An empty code column means the leaderboard links none.

A paper without a page of ours hasn't been read by us. Check the licence in a code's repository before you reuse it. The ones we checked are in [code/](code/).

153 papers and entries over 1474 open cells. 38 of them have a code link or name a library.

## Heisenberg

45 open cells.

| Paper | Variational | Projected | Other | Method | Code |
|---|---:|---:|---:|---|---|
| [Wu et al. (2024)](https://doi.org/10.1126/science.adg9774), [our page](papers/wu-2024.md) | 7 |  |  | VMC (PP), DMRG, VMC (2D RNN) | uses [mVMC](https://github.com/issp-center-dev/mVMC), [run scripts](https://github.com/varbench/methods/tree/main/scripts/Heisenberg) and 1 more |
| [Merali et al. (2026)](https://doi.org/10.48550/arxiv.2605.13807) | 7 |  |  | VMC (minGRU) | [ParallelScan-RNNs/PSR-NQS](https://github.com/ParallelScan-RNNs/PSR-NQS) |
| [Raikos et al. (2026)](https://doi.org/10.48550/arxiv.2611.18840), [our page](papers/raikos-2026.md) | 6 |  | 3 | VMC (ViT) |  |
| [Astrakhantsev et al. (2021)](https://doi.org/10.1103/physrevx.11.041021) | 5 |  |  | VMC (PP) | uses [mVMC](https://github.com/issp-center-dev/mVMC) |
| [Viteritti et al. (2026)](https://doi.org/10.48550/arxiv.2602.02665), [our page](papers/viteritti-2026-thermodynamic-limit.md) | 4 |  | 4 | VMC (ViT) |  |
| [Baldelli & Vicentini (2026)](https://doi.org/10.48550/arxiv.2612.08449) | 4 |  |  | VMC (ViT) |  |
| [Pohle et al. (2023)](https://doi.org/10.48550/arxiv.2311.11561), [our page](papers/pohle-2023.md) | 3 |  | 3 | VMC (PP + RBM), VMC (PP) | uses [mVMC](https://github.com/issp-center-dev/mVMC), [run scripts](https://github.com/varbench/methods/tree/main/scripts/Heisenberg) |
| [Iqbal et al. (2018)](https://doi.org/10.1103/physrevb.97.115127) | 3 |  |  | VMC (Gutzwiller) |  |
| yiannosste, accepted entry | 1 |  |  | VMC (GCNN) | [Yiannosste/qmbl-agent](https://github.com/Yiannosste/qmbl-agent) |
| [Zhang & Li (2020)](https://doi.org/10.1103/physrevb.102.195106) | 1 |  |  | VMC (Gutzwiller) |  |
| [Iqbal et al. (2011)](https://doi.org/10.1103/physrevb.83.100404) | 1 |  |  | VMC (Gutzwiller) |  |
| [Cheng & Li (2026)](https://doi.org/10.1103/dsr3-sjt6) | 1 |  |  | VMC (RVB) |  |
| [Roth et al. (2022)](https://doi.org/10.48550/arxiv.2211.07749), [our page](papers/roth-2023-gcnn.md) | 1 |  |  | VMC (GCNN) | uses [NetKet](https://www.netket.org/) |
| jquesnelle, accepted entry | 1 |  |  | VMC (ResNet) | [NousResearch/qmbl-nqs-submissions](https://github.com/NousResearch/qmbl-nqs-submissions) |
| [Iqbal et al. (2013)](https://doi.org/10.1103/physrevb.87.060405) |  | 2 | 1 | FN-GFMC (U(1) Dirac spin liquid), VMC (Gutzwiller) |  |
| [Iqbal et al. (2014)](https://doi.org/10.1103/physrevb.89.020407) |  |  | 1 | VMC (Gutzwiller) |  |

## J1-J2

97 open cells.

| Paper | Variational | Projected | Other | Method | Code |
|---|---:|---:|---:|---|---|
| [Liang et al. (2023)](https://doi.org/10.1088/2632-2153/acc56a) | 21 |  |  | VMC (CNN) |  |
| [Golubev et al. (2026)](https://doi.org/10.48550/arxiv.2606.04558), [our page](papers/golubev-2026-vit-rows.md) | 17 |  |  | VMC (ViT) | uses [NetKet](https://www.netket.org/) |
| [Chen et al. (2023)](https://doi.org/10.52202/075280-0022) | 7 |  |  | VMC (ANTN) |  |
| [Hu et al. (2013)](https://doi.org/10.48550/arxiv.1304.2630), [our page](papers/hu-2013.md) | 6 |  | 8 | VMC (Gutzwiller) |  |
| He (2026), accepted entry | 5 |  |  | DMRG | [Marvin-He/qmbl-mps](https://github.com/Marvin-He/qmbl-mps) |
| [Li et al. (2022)](https://doi.org/10.1109/tpds.2022.3145163) | 5 |  |  | VMC (CNN) |  |
| [Iqbal et al. (2016)](https://doi.org/10.48550/arXiv.1601.06018) | 4 |  | 5 | VMC (Gutzwiller), DMRG |  |
| [Rende et al. (2024)](https://doi.org/10.1103/physrevresearch.6.043280) | 4 |  |  | VMC (ViT), DMRG |  |
| yiannosste, accepted entry | 4 |  |  | DMRG | [Yiannosste/qmbl-agent](https://github.com/Yiannosste/qmbl-agent) |
| [Nomura & Imada (2021)](https://doi.org/10.1103/physrevx.11.031034) | 3 |  |  | VMC (RBM + PP) | uses [mVMC](https://github.com/issp-center-dev/mVMC) |
| patunz, accepted entry, [our page](papers/patunz-2026-j1j2.md) | 3 |  |  | VMC (GCNN) | [patunz/qmbl-j1j2-square](https://github.com/patunz/qmbl-j1j2-square) |
| [Fan et al. (2026)](https://doi.org/10.48550/arxiv.2603.14425), [our page](papers/fan-2026-cnn-mps.md) | 3 |  |  | VMC (CNN-MPS) |  |
| [Chen et al. (2022)](https://doi.org/10.48550/arxiv.2206.14307) | 3 |  |  | VMC (RBM) |  |
| [Roth et al. (2022)](https://doi.org/10.48550/arxiv.2211.07749), [our page](papers/roth-2023-gcnn.md) | 3 |  |  | VMC (GCNN) | uses [NetKet](https://www.netket.org/) |
| [Shrivastava & Basu (2026)](https://doi.org/10.48550/arxiv.2611.19801) | 2 |  | 2 | DMRG |  |
| jquesnelle, accepted entry | 2 |  |  | VMC (ResNet) | [NousResearch/qmbl-nqs-submissions](https://github.com/NousResearch/qmbl-nqs-submissions) |
| [Viteritti et al. (2023)](https://doi.org/10.1103/physrevlett.130.236401) | 1 |  |  | DMRG |  |
| [Fu et al. (2022)](https://doi.org/10.48550/arxiv.2206.07370) | 1 |  |  | VMC (LCN) |  |
| [Wu et al. (2024)](https://doi.org/10.1126/science.adg9774), [our page](papers/wu-2024.md) | 1 |  |  | VMC (RBM + PP) | uses [mVMC](https://github.com/issp-center-dev/mVMC) |
| [Peng & Chan (2025)](https://doi.org/10.1103/r7c3-zq4b) | 1 |  |  | VMC (PEPS) |  |
| D4-equivariant Marshall-sign CNN, verified entry | 1 |  |  | D4-equivariant Marshall-sign CNN, verified entry |  |
| [Wang et al. (2011)](https://doi.org/10.48550/arxiv.1112.3331), [our page](papers/wang-2016.md) |  |  | 15 | cluster update (TPS) |  |
| [Gong et al. (2013)](https://doi.org/10.48550/arxiv.1311.5962) |  |  | 8 | DMRG |  |
| [Lin et al. (2022)](https://doi.org/10.1088/1674-1056/ac615f) |  | 6 |  | FN-GFMC (RBM) |  |
| [Papastathopoulos-Katsaros et al. (2022)](https://doi.org/10.1021/acs.jctc.2c00338) |  | 4 |  | cCCSD |  |
| [Lin et al. (2024)](https://doi.org/10.1103/physrevb.109.235133) |  | 2 |  | FN-GFMC (PEPS) |  |
| [Shrikhande et al. (2026)](https://doi.org/10.1103/kq3v-whcq) |  |  | 1 | vDBF |  |
| [Viteritti et al. (2026)](https://doi.org/10.48550/arxiv.2602.02665), [our page](papers/viteritti-2026-thermodynamic-limit.md) |  |  | 1 | VMC (ViT) |  |

## Shastry-Sutherland

9 open cells.

| Paper | Variational | Projected | Other | Method | Code |
|---|---:|---:|---:|---|---|
| [Viteritti et al. (2025)](https://doi.org/10.1103/physrevb.111.134411), [our page](papers/viteritti-2025-shastry.md) | 5 |  | 1 | VMC (Transformer) |  |
| [Nutakki et al. (2025)](https://doi.org/10.1103/ybgv-35jm), [our page](papers/nutakki-2025-convnext.md) | 1 |  |  | VMC (ConvNeXt) | [NeuralQXLab/convnextnnqs](https://github.com/NeuralQXLab/convnextnnqs) |
| yiannosste, accepted entry | 1 |  |  | VMC (GCNN) | [Yiannosste/qmbl-agent](https://github.com/Yiannosste/qmbl-agent) |
| [Chen & Liu (2026)](https://doi.org/10.1103/hvlq-d179) | 1 |  |  | VMC (Gutzwiller) |  |
| [Liu et al. (2024)](https://doi.org/10.1103/physrevlett.133.026502) | 1 |  |  | VMC (PEPS) |  |
| [Maity et al. (2025)](https://doi.org/10.48550/arxiv.2501.00096), [our page](papers/maity-2025-shastry-partons.md) |  |  | 3 | VMC (Gutzwiller) |  |

## Hubbard

119 open cells.

| Paper | Variational | Projected | Other | Method | Code |
|---|---:|---:|---:|---|---|
| [Wu et al. (2024)](https://doi.org/10.1126/science.adg9774), [our page](papers/wu-2024.md) | 30 | 3 | 2 | VAFQMC, DMRG, FN-GFMC (Jastrow + BF) and others | [run scripts](https://github.com/varbench/methods/tree/main/programs/dmrg_itensors_hubbard), [run scripts](https://github.com/varbench/methods/tree/main/scripts/Hubbard) |
| [Marino et al. (2022)](https://doi.org/10.21468/scipostphys.12.6.180) | 21 |  |  | VMC (Jastrow + BF) |  |
| [Gu et al. (2026)](https://doi.org/10.1038/s41467-026-74028-6) | 14 |  | 1 | VMC (transformer BF) | [bytedance/laqx](https://github.com/bytedance/laqx) |
| [Roth et al. (2025)](https://doi.org/10.48550/arxiv.2511.07566), [our page](papers/roth-hidden-pfaffian-2025.md) | 11 |  |  | VMC (HFPS) | uses [Quantax](https://github.com/ChenAo-Phys/quantax) |
| scidis, accepted entry | 9 |  |  | VMC (Backflow), VMC (SJ), VMC (Pair state) | [OleSpjeldnas/scidis-discoveries](https://github.com/OleSpjeldnas/scidis-discoveries) |
| [Liu et al. (2025)](https://doi.org/10.1103/r4q9-4yvj), [our page](papers/liu-2025.md) | 6 |  | 7 | simple update (fPEPS), DMRG | [hczhai/2d-hubbard-dmrg-2024](https://github.com/hczhai/2d-hubbard-dmrg-2024) |
| Devin, accepted entry | 6 |  |  | VMC (SJB) Alex Kaplan /, VMC (BCS backflow) Alex Kaplan /, VMC (NNBF) Alex Kaplan / and others | [alkaplan/qmbl-hubbard-6x48](https://github.com/alkaplan/qmbl-hubbard-6x48), [alkaplan/qmbl-hubbard-6x6](https://github.com/alkaplan/qmbl-hubbard-6x6) and 1 more |
| [Gu et al. (2026)](https://doi.org/10.1103/2kq2-5g5q) | 4 | 8 |  | VMC (SCALE), FN-GFMC (SCALE), FN-GFMC (ACE) and others | uses [LaQX](https://github.com/bytedance/laqx) |
| [Liang (2025)](https://doi.org/10.48550/arXiv.2507.01856), [our page](papers/liang-tensor-backflow-2025.md) | 3 |  |  | VMC (tensor BF) |  |
| [Shang & Yang (2026)](https://doi.org/10.48550/arxiv.2611.16430), [our page](papers/shang-2026.md) | 2 |  | 3 | VMC (MR-nVAFQMC), VMC (nVAFQMC) |  |
| [Chi et al. (2026)](https://doi.org/10.48550/arxiv.2611.26604), [our page](papers/chi-neural-gaussian-peps-2026.md) | 2 |  | 1 | VMC (NN-GPEPS) | [Chi-RZ/neural_gpeps](https://github.com/Chi-RZ/neural_gpeps) |
| [Chen et al. (2026)](https://doi.org/10.48550/arxiv.2610.30321), [our page](papers/chen-stripes-superconductivity-2026.md) | 2 |  |  | VMC (NN-fPEPS), VMC (Pfaffian backflow) |  |
| [Rende et al. (2026)](https://doi.org/10.48550/arxiv.2608.12465), [our page](papers/rende-2026.md) | 2 |  |  | VMC (SBP) |  |
| [Loehr & Clark (2025)](https://doi.org/10.48550/arxiv.2510.26906), [our page](papers/loehr-2025.md) | 1 |  | 2 | VMC (NNBF) |  |
| [Viteritti et al. (2026)](https://doi.org/10.48550/arxiv.2604.21978), [our page](papers/viteritti-2026.md) | 1 |  | 1 | VMC (transformer BF) |  |
| [Du et al. (2026)](https://doi.org/10.1103/x8vl-qf14) | 1 |  |  | DMRG |  |
| [Huang et al. (2026)](https://doi.org/10.48550/arxiv.2609.26544), [our page](papers/huang-low-rank-backflow-2026.md) | 1 |  |  | VMC (NNBF) |  |
| Kaplan (2026), accepted entry | 1 |  |  | VMC (SJB) | [alkaplan/qmbl-hubbard-6x48](https://github.com/alkaplan/qmbl-hubbard-6x48) |
| [Liang (2026)](https://doi.org/10.48550/arxiv.2609.22618) | 1 |  |  | VMC (tensor BF) |  |
| [Shi & Zhang (2013)](https://doi.org/10.1103/physrevb.88.125132) |  | 6 |  | CP-AFQMC, CP-AFQMC (UHF) |  |
| [Levy et al. (2023)](https://doi.org/10.48550/arxiv.2308.08594), [our page](papers/levy-2024.md) |  | 4 |  | CP-AFQMC |  |
| [Xu et al. (2022)](https://doi.org/10.1103/physrevresearch.4.013239), [our page](papers/xu-2022.md) |  | 2 |  | CP-AFQMC (stripe) |  |
| [Shrikhande et al. (2026)](https://doi.org/10.1103/kq3v-whcq) |  |  | 2 | vDBF |  |
| [Luo & Clark (2019)](https://doi.org/10.1103/physrevlett.122.226401), [our page](papers/luo-clark-2019.md) |  |  | 1 | VMC (NNBF) |  |
| [Gu et al. (2026)](https://doi.org/10.48550/arxiv.2611.04333) |  | 1 |  | FN-GFMC (SCALE) | [bytedance/laqx](https://github.com/bytedance/laqx) |

## t-J

10 open cells.

| Paper | Variational | Projected | Other | Method | Code |
|---|---:|---:|---:|---|---|
| [Dong et al. (2020)](https://doi.org/10.1038/s41535-020-0226-4), [our page](papers/dong-2020.md) | 4 |  |  | VMC (fPEPS) |  |
| yiannosste, accepted entry | 2 |  |  | DMRG | [Yiannosste/qmbl-agent](https://github.com/Yiannosste/qmbl-agent) |
| scidis, accepted entry | 2 |  |  | VMC (Backflow), VMC (Pair state) | [OleSpjeldnas/scidis-discoveries](https://github.com/OleSpjeldnas/scidis-discoveries) |
| [McCulloch et al. (2001)](https://doi.org/10.1080/13642810108208574) | 1 |  | 1 | DMRG |  |
| [Cui et al. (2026)](https://doi.org/10.1103/c75n-7j8f) | 1 |  |  | DMRG |  |
| [Sorella et al. (2002)](https://doi.org/10.1103/physrevlett.88.117002), [our page](papers/sorella-2002.md) |  | 1 | 1 | FN-GFMC (Gutzwiller), VMC (Gutzwiller) |  |
| [Shih et al. (2001)](https://doi.org/10.1016/s0022-3697(01) |  |  | 1 | Power-Lanczos |  |

## Holstein

29 open cells.

| Paper | Variational | Projected | Other | Method | Code |
|---|---:|---:|---:|---|---|
| ED [jjoshua2 (code)](https://github.com/jjoshua2/open-proble | 17 |  |  | ED | [jjoshua2/open-problems](https://github.com/jjoshua2/open-problems/tree/d81560ff) |
| [Chakraborty et al. (2014)](https://doi.org/10.1103/physrevb.89.035146) | 7 |  |  | DMRG, ED |  |
| [Stolpp et al. (2021)](https://doi.org/10.1016/j.cpc.2021.108106) | 3 |  |  | DMRG |  |
| [Lee et al. (2021)](https://doi.org/10.1103/physrevb.103.115123) | 1 | 1 |  | DMRG, CP-AFQMC (TP-LLF(2)) |  |
| [Bonča et al. (1999)](https://doi.org/10.1103/physrevb.60.1633), [our page](papers/bonca-1999.md) | 1 |  |  | ED H. Fehske (unpublished), quoted in |  |

## Hubbard-Holstein

43 open cells.

| Paper | Variational | Projected | Other | Method | Code |
|---|---:|---:|---:|---|---|
| [Sandhoefer & Chan (2016)](https://doi.org/10.1103/physrevb.94.085115) | 14 |  | 28 | DMET, DMRG H. Fehske and E. Jeckelmann (unpublished), quoted in |  |
| [Islam et al. (2026)](https://doi.org/10.1063/5.0320786) |  |  | 1 | bootstrap embedding |  |

## Bose-Hubbard

8 open cells.

| Paper | Variational | Projected | Other | Method | Code |
|---|---:|---:|---:|---|---|
| [Denis & Carleo (2025)](https://doi.org/10.22331/q-2025-06-17-1772) | 8 |  |  | VMC (NBFJ) | [run scripts](https://doi.org/10.5281/zenodo.15632176) |

## Transverse-field Ising

24 open cells.

| Paper | Variational | Projected | Other | Method | Code |
|---|---:|---:|---:|---|---|
| [Lubasch et al. (2014)](https://doi.org/10.1103/physrevb.90.064425), [our page](papers/lubasch-2014.md) | 18 |  |  | full update (PEPS) |  |
| [Dao (2026)](https://doi.org/10.48550/arxiv.2606.25600), [our page](papers/dao-2026.md) | 2 |  |  | DMRG |  |
| [Wang et al. (2023)](https://doi.org/10.48550/arxiv.2308.09664) | 2 |  |  | VMC (aCNN) |  |
| [Hibat-Allah et al. (2020)](https://doi.org/10.1103/physrevresearch.2.023358) | 1 |  |  | DMRG |  |
| [Ganahl et al. (2023)](https://doi.org/10.1103/prxquantum.4.010317) | 1 |  |  | DMRG |  |
| [Yu et al. (2024)](https://doi.org/10.48550/arxiv.2411.07194) |  | 1 |  | CP-AFQMC (tensor train) |  |

## Impurity

8 open cells.

| Paper | Variational | Projected | Other | Method | Code |
|---|---:|---:|---:|---|---|
| [Wu et al. (2024)](https://doi.org/10.1126/science.adg9774), [our page](papers/wu-2024.md) | 8 |  |  | DMRG | [run scripts](https://github.com/varbench/methods/tree/main/scripts/Impurity) |

## Electron gas, 3D

249 open cells.

| Paper | Variational | Projected | Other | Method | Code |
|---|---:|---:|---:|---|---|
| [Azadi & Drummond (2022)](https://doi.org/10.1103/physrevb.105.245135), [our page](papers/azadi-2022.md) | 135 | 135 |  | VMC (SJ), FN-DMC (SJ), VMC (SJB) and others | uses [CASINO](https://vallico.net/casinoqmc/) |
| patunz, accepted entry, [our page](papers/patunz-2026.md) | 24 |  |  | VMC (SJB) | [patunz/qmbl-heg2d](https://github.com/patunz/qmbl-heg2d) |
| [Pescia et al. (2024)](https://doi.org/10.1103/physrevb.110.035108), [our page](papers/pescia-2024.md) | 22 | 12 |  | VMC (MP-NQS), FN-DMC (SJ) | uses [NetKet 3](https://www.netket.org/) |
| [Kwon et al. (1998)](https://doi.org/10.1103/physrevb.58.6800), [our page](papers/kwon-1998.md) | 16 |  |  | VMC (SJ) |  |
| [Liu et al. (2026)](https://doi.org/10.48550/arxiv.2604.15888), [our page](papers/liu-2026.md) | 15 |  |  | VMC (MP-NQS), VMC (FermiNet) |  |
| [Wilson et al. (2023)](https://doi.org/10.1103/physrevb.107.235139), [our page](papers/wilson-2023.md) | 13 | 19 |  | VMC (WAP-net), FN-DMC (iterative BF), VMC (iterative BF) |  |
| [Cassella et al. (2023)](https://doi.org/10.1103/physrevlett.130.036401), [our page](papers/cassella-2023.md) | 13 | 11 |  | VMC (FermiNet), FN-DMC (SJB) | uses [FermiNet](https://github.com/google-deepmind/ferminet), uses [CASINO](https://vallico.net/casinoqmc/) |
| jjoshua2, accepted entry | 3 |  |  | VMC (SJB) | [jjoshua2/open-problems](https://github.com/jjoshua2/open-problems) |
| [Li et al. (2022)](https://doi.org/10.1038/s41467-022-35627-1) | 1 |  |  | VMC (DeepSolid) | [bytedance/DeepSolid](https://github.com/bytedance/DeepSolid) |
| [Shepherd et al. (2014)](https://doi.org/10.1063/1.4867783) |  |  | 59 | dRPA, CCD, rxmCCD and others |  |
| [Lee et al. (2019)](https://doi.org/10.1063/1.5109572) |  | 10 |  | ph-AFQMC (RHF) | uses [QMCPACK](https://qmcpack.org/) |
| [Liao et al. (2021)](https://doi.org/10.1103/physrevresearch.3.033072) |  |  | 9 | DCD, TC-DCD |  |
| [Shepherd et al. (2012)](https://doi.org/10.1063/1.4720076) |  |  | 8 | FCIQMC |  |
| [Gurtubay et al. (2010)](https://doi.org/10.1088/0953-8984/22/6/065501), [our page](papers/gurtubay-2010.md) |  | 4 |  | FN-DMC | uses [CASINO 2.1.400](https://vallico.net/casinoqmc/) |
| [Fantoni (2013)](https://doi.org/10.1140/epjb/e2013-40204-3) |  | 4 |  | FN-DMC |  |
| [López Ríos et al. (2006)](https://doi.org/10.1103/physreve.74.066701), [our page](papers/lopez-rios-2006.md) |  | 3 |  | FN-DMC (SJB) | uses [CASINO](https://vallico.net/casinoqmc/) |
| [Butler et al. (2024)](https://doi.org/10.1063/5.0222773) |  | 2 |  | CCD | [butler-julie/HEG-SRE](https://github.com/butler-julie/HEG-SRE) |
| [Spencer & Thom (2016)](https://doi.org/10.1063/1.4942173) |  |  | 1 | CCSDT |  |
| [Neufeld & Thom (2017)](https://doi.org/10.1063/1.5003794) |  |  | 1 | CCSDTQ5 | uses [HANDE-QMC](https://github.com/hande-qmc/hande) |
| [Shepherd et al. (2012)](https://doi.org/10.1103/physrevb.85.081103) |  |  | 1 | FCIQMC |  |

## Electron gas, 2D

73 open cells.

| Paper | Variational | Projected | Other | Method | Code |
|---|---:|---:|---:|---|---|
| [Tanatar & Ceperley (1989)](https://doi.org/10.1103/physrevb.39.5005), [our page](papers/tanatar-1989.md) | 35 | 12 |  | VMC (SJ), FN-GFMC (SJ) |  |
| patunz, accepted entry, [our page](papers/patunz-2026.md) | 18 |  |  | VMC (SJB) | [patunz/qmbl-heg2d](https://github.com/patunz/qmbl-heg2d) |
| jjoshua2, accepted entry | 9 |  |  | HF, VMC (SJB) | [jjoshua2/qmbl-artifacts](https://github.com/jjoshua2/qmbl-artifacts), [jjoshua2/open-problems](https://github.com/jjoshua2/open-problems) |
| [Kwon et al. (1993)](https://doi.org/10.1103/physrevb.48.12037), [our page](papers/kwon-1993.md) | 5 |  |  | VMC (SJB), VMC (SJ) |  |
| [Dai et al. (2026)](https://doi.org/10.48550/arxiv.2609.10186), [our page](papers/dai-2026.md) | 2 |  |  | VMC (TorFormer) |  |
| [Azadi et al. (2024)](https://doi.org/10.1103/physrevb.110.245145), [our page](papers/azadi-2024.md) | 1 | 1 |  | VMC (SJ), FN-DMC | uses [CASINO](https://vallico.net/casinoqmc/) |
| [Li et al. (2026)](https://doi.org/10.48550/arxiv.2607.25872), [our page](papers/li-2026-funet.md) | 1 | 1 |  | VMC (Fermi Sets), FP-DMC (Fermi Sets) |  |
| [Gaggioli et al. (2026)](https://doi.org/10.48550/arxiv.2607.08616), [our page](papers/gaggioli-2026.md) | 1 | 1 |  | VMC (self-attention), FN-DMC (SJB) |  |
| [Xie et al. (2023)](https://doi.org/10.21468/scipostphys.14.6.154), [our page](papers/xie-2023.md) | 1 |  |  | VMC (NCT) | [fermiflow/CoulombGas](https://github.com/fermiflow/CoulombGas) |
| [Motta et al. (2015)](https://doi.org/10.1063/1.4934666), [our page](papers/motta-2015.md) |  | 10 |  | FN-DMC (SJB), ph-AFQMC (HF) |  |

## Hydrogen chain

204 open cells.

| Paper | Variational | Projected | Other | Method | Code |
|---|---:|---:|---:|---|---|
| [Motta et al. (2017)](https://doi.org/10.1103/physrevx.7.031059), [our page](papers/motta-2017.md) | 157 | 165 | 113 | ph-AFQMC, DMRG, DMET and others |  |
| [Pfau et al. (2020)](https://doi.org/10.1103/physrevresearch.2.033429), [our page](papers/pfau-2020.md) | 10 |  |  | VMC (FermiNet) |  |
| [Hachmann et al. (2006)](https://doi.org/10.1063/1.2345196) | 9 |  | 6 | LDMRG, CCSD(T), MP2 |  |
| [Hermann et al. (2020)](https://doi.org/10.1038/s41557-020-0544-y) | 9 |  |  | VMC (PauliNet) |  |
| [Motta et al. (2020)](https://doi.org/10.1103/physrevx.10.031058), [our page](papers/motta-2020.md) | 4 | 1 | 3 | HF, MP2, CCSD |  |
| [Olevano & Trevisanutto (2026)](https://doi.org/10.48550/arxiv.2612.17078) | 1 |  |  | James–Coolidge |  |
| [Li et al. (2023)](https://doi.org/10.1021/acs.jctc.3c00319) | 1 |  |  | VQE | [tencent-quantum-lab/TenCirChem](https://github.com/tencent-quantum-lab/TenCirChem) |
| scidis, accepted entry | 1 |  |  | DMRG | [OleSpjeldnas/scidis-discoveries](https://github.com/OleSpjeldnas/scidis-discoveries) |
| [Guther et al. (2020)](https://doi.org/10.1063/5.0005754) |  | 1 |  | FCIQMC | [ghb24/NECI_STABLE](https://github.com/ghb24/NECI_STABLE) |

## Hydrogen sheet

3 open cells.

| Paper | Variational | Projected | Other | Method | Code |
|---|---:|---:|---:|---|---|
| [Lin et al. (2022)](https://doi.org/10.1016/j.jcp.2022.111765) | 2 |  | 2 | VMC (FermiNet), FCI, VMC (FermiNet-GA) |  |
| [Kessler & Kühne (2026)](https://doi.org/10.48550/arxiv.2605.17083), [our page](papers/kessler-2026.md) | 1 |  |  | VMC (NNAGP) |  |
| [Genovese et al. (2019)](https://doi.org/10.1063/1.5081933) |  | 1 |  | LR-DMC (JAGP) |  |

## Atom

114 open cells.

| Paper | Variational | Projected | Other | Method | Code |
|---|---:|---:|---:|---|---|
| [Wang et al. (2024)](https://doi.org/10.1063/5.0207853) | 59 |  |  | VMC (FermiNet) |  |
| [Jiang et al. (2025)](https://doi.org/10.48550/arxiv.2508.02570) | 13 |  | 4 | VMC (LAVA), VMC (LapNet) |  |
| [Li et al. (2022)](https://doi.org/10.1103/physrevresearch.4.013021) | 12 |  |  | VMC (FermiNet) |  |
| [Wilson et al. (2021)](https://doi.org/10.48550/arxiv.2103.12570) | 9 | 8 |  | FN-DMC (FermiNet*), HF, VMC (FermiNet) |  |
| [Li et al. (2024)](https://doi.org/10.1038/s42256-024-00794-x) | 6 |  |  | VMC (LapNet) |  |
| [Glehn et al. (2022)](https://doi.org/10.48550/arxiv.2211.13672) | 6 |  |  | VMC (Psiformer), VMC (FermiNet) |  |
| [Pfau et al. (2024)](https://doi.org/10.1126/science.adn0137) | 4 |  |  | VMC (FermiNet), VMC (Psiformer) |  |
| [Pfau et al. (2020)](https://doi.org/10.1103/physrevresearch.2.033429), [our page](papers/pfau-2020.md) | 2 |  | 10 | HF, UCCSD(T) |  |
| [Entwistle et al. (2023)](https://doi.org/10.1038/s41467-022-35534-5) | 1 |  |  | VMC (PauliNet) |  |
| [Schätzle et al. (2021)](https://doi.org/10.1063/5.0032836) | 1 |  |  | VMC (PauliNet) |  |
| [Gao et al. (2026)](https://doi.org/10.48550/arxiv.2603.14515) | 1 |  |  | VMC (Excited Pfaffian) |  |

## Molecule

348 open cells.

| Paper | Variational | Projected | Other | Method | Code |
|---|---:|---:|---:|---|---|
| [Gao et al. (2026)](https://doi.org/10.48550/arxiv.2610.12985) | 88 |  |  | VMC (NucleoNet) |  |
| [Wang et al. (2024)](https://doi.org/10.1063/5.0207853) | 69 |  |  | VMC (FermiNet) |  |
| [Cassella et al. (2024)](https://doi.org/10.1038/s41467-024-49290-1) | 47 |  |  | VMC (FermiNet) |  |
| [Schätzle et al. (2026)](https://doi.org/10.1038/s43588-026-01065-y) | 26 |  |  | VMC (DeepQMC), VMC (Psiformer) |  |
| [Li et al. (2024)](https://doi.org/10.1038/s42256-024-00794-x) | 26 |  |  | VMC (LapNet) |  |
| [Pfau et al. (2024)](https://doi.org/10.1126/science.adn0137) | 21 |  |  | VMC (Psiformer), VMC (FermiNet) |  |
| [Gao et al. (2026)](https://doi.org/10.48550/arxiv.2603.14515) | 14 |  |  | VMC (Excited Pfaffian) |  |
| [Entwistle et al. (2023)](https://doi.org/10.1038/s41467-022-35534-5) | 7 |  |  | VMC (PauliNet) |  |
| [Glehn et al. (2022)](https://doi.org/10.48550/arxiv.2211.13672) | 7 |  |  | VMC (Psiformer) |  |
| [Jiang et al. (2025)](https://doi.org/10.48550/arxiv.2508.02570) | 6 |  | 7 | VMC (LapNet), VMC (LAVA) |  |
| [Hermann et al. (2020)](https://doi.org/10.1038/s41557-020-0544-y) | 5 |  |  | VMC (PauliNet) |  |
| [Li et al. (2022)](https://doi.org/10.1103/physrevresearch.4.013021) | 5 |  |  | VMC (FermiNet) |  |
| [Schätzle et al. (2021)](https://doi.org/10.1063/5.0032836) | 3 |  |  | HF, VMC (PauliNet) |  |
| [Kessler & Kühne (2026)](https://doi.org/10.48550/arxiv.2605.17083), [our page](papers/kessler-2026.md) | 3 |  |  | VMC (NNAGP) |  |
| [Pfau et al. (2020)](https://doi.org/10.1103/physrevresearch.2.033429), [our page](papers/pfau-2020.md) | 1 |  | 37 | UCCSD(T), HF, RCCSD(T) |  |
| [Genovese et al. (2019)](https://doi.org/10.1063/1.5081933) | 1 | 2 |  | LR-DMC (JAGP), VMC (JAGP) |  |
| [Olevano & Trevisanutto (2026)](https://doi.org/10.48550/arxiv.2612.17078) | 1 |  |  | James–Coolidge |  |

## Hydrogen solid

11 open cells.

| Paper | Variational | Projected | Other | Method | Code |
|---|---:|---:|---:|---|---|
| [Linteau et al. (2026)](https://doi.org/10.1103/t72h-tkcx) | 11 |  |  | VMC (MPNN backflow) |  |
| [Holzmann et al. (2003)](https://doi.org/10.1103/physreve.68.046707), [our page](papers/holzmann-2003.md) |  | 3 |  | FN-DMC (SJB), FN-DMC (SJ) |  |

## Quantum dot, 2D

80 open cells.

| Paper | Variational | Projected | Other | Method | Code |
|---|---:|---:|---:|---|---|
| [Nordhagen et al. (2023)](https://doi.org/10.3389/fphy.2023.1061580) | 18 |  |  | VMC (RBM), VMC (SJ) | [evenmn/VMaChine](https://github.com/evenmn/VMaChine) |
| [Pederiva et al. (2000)](https://doi.org/10.1103/physrevb.62.8120) | 10 | 9 | 9 | VMC (SJ), LSDA, FN-DMC (SJ) |  |
| [Zaklama et al. (2026)](https://doi.org/10.48550/arxiv.2603.02346) | 9 |  |  | VMC (Fermi Sets) |  |
| VMC (SJ) [Høgberget (2013)](https://hdl.handle.net/10852/371 | 8 |  |  | VMC (SJ) |  |
| [Perez Fadon et al. (2025)](https://doi.org/10.1063/5.0256827) | 6 |  |  | VMC (FermiNet) |  |
| [Rontani et al. (2006)](https://doi.org/10.1063/1.2179418) | 5 |  |  | FCI |  |
| [Waltersson et al. (2013)](https://doi.org/10.1103/physrevb.87.035112) | 3 | 10 |  | FCI, CCSD |  |
| [Freitas et al. (2025)](https://doi.org/10.1103/x6cj-b6lj) | 3 |  |  | VMC (FermiNet) |  |
| [Ghosal et al. (2007)](https://doi.org/10.1103/physrevb.76.085341) | 1 | 4 |  | FN-DMC (SJ), VMC (SJ) |  |
| [Dai & Soljačić (2026)](https://doi.org/10.48550/arxiv.2601.06939) | 1 |  |  | VMC (Psiformer) |  |
| [Yuan et al. (2017)](https://doi.org/10.1063/1.4995615) |  | 5 | 31 | IM-SRG(2), MP2, CCSD |  |
| FN-DMC (SJ) [Høgberget (2013)](https://hdl.handle.net/10852/ |  | 16 |  | FN-DMC (SJ) |  |
| [Kylänpää & Räsänen (2017)](https://doi.org/10.1103/physrevb.96.205445) |  |  | 14 | PIMC |  |
| [Lohne et al. (2011)](https://doi.org/10.1103/physrevb.84.115302) |  | 4 | 3 | CCSD(T), FN-DMC |  |
