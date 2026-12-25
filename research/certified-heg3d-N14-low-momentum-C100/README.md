# Low/moderate-q selected disconnected and connected CI pilot, N14 SC Gamma HEG rs=.8

Improved prior exact C100 cusp-tail selected CI upper 1.0704144571 Ha/e to **1.0694463160 Ha/e** (exact interval [1.0694463159,1.0694463160]), 551,973 determinants. Total gain 968.1411 µHa/e, ~63.4% of original gap to pending Mark-owned pair-amplitude PR #338 (1.0688865±.0000115, one qualified verifier seed with tails warning). Final remains 559.816 µHa/e above pending, so no public submission or competing stronger-record claim. Actual metadata pinned blob in metadata.json; no new Hamiltonian or system assumption. All exact states, negative memory control and intermediate stages archived.

## Method
The fixed C100 parent has 151,973 determinants, exact integer-rounded vector and contraction from qmbl_cusp_tail/frozen. All states have 7+7 spin and zero total momentum, orbitals sorted by (norm², mx,my,mz), up spin followed by down, 4169 spatial orbitals. We focus low/moderate modes instead of further high-q cusp tail. Existing physical Hamiltonian and 12-spectator key exact contraction proof from prior cusp pilot (independent full-base equality, 360-state direct pairwise integer fermion audit). All new numerical vectors are only trial-generation; exact archived integer states define rigorous upper bounds, physical Hermitian expectation.

Stage1: coherent signed disconnected T2²/2 amplitudes from top 2500 low-C25 doubles, summing all disjoint pair partitions with canonical fermion signs (rather than max absolute product). Product rank by squared amplitude × kinetic excess. Select 100k new quad states. Independently rank connected residuals from top 1500 largest low-C25 amplitudes, creating orbitals inside |k|²≤16 and total kinetic integer sum ≤48; sum signed contributions, rank squared residual / kinetic excess, select 50k additional (overlap with old basis and selected products excluded). Initial coefficients from product or -0.05×residual/kinetic excess; heuristic only. A previous 2000-parent full candidate sort ran out of capped memory during ranking (selection_2000_memory_cap.log). The successful 1500-parent selection used bounded top heap, about 14.92m candidate residuals. Matrix-free diagonal-preconditioned Rayleigh refinement 40 steps.

Stage2: update parent to exact stage1 vector. 4000 doubles, 50k additional product states and 100k residuals, same 1500-parent/16/48 selection. Matrix-free 40 steps.

Stage3: specifically test higher disconnected T2×T3 and T2×rank4 product proxy, using top 2500 triple/quad parents and 1000 doubles; for rank6 the initial coefficient is divided by three to reflect repeated partitions in pure T2³/6. This is only a selection/initialization heuristic, not a coupled-cluster approximation to energy. 50k product and 50k residual states from top 1000 triple/quad parents, creation cutoff12 and total kinetic sum≤48; only rank5/6 accepted. Matrix-free 35 steps. No further experiment after this stage.

## Exact results and resource costs
| stage | dim | selected rank counts | certified upper Ha/e | incremental gain µHa/e | selection/refinement/contraction seconds (wall) |
|---|---:|---|---:|---:|---|
| parent | 151973 | previous | 1.0704144571 | — | previous |
| 1 | 301973 | rank3 40062, rank4 109938 | 1.0696257580 | 788.6991 | 51.816 / 63.994 / 13.508 |
| 2 | 451973 | rank3 36931, rank4 113069 | 1.0694642841 | 161.4739 | 48.222 / 74.615 / 14.499 |
| 3 | 551973 | rank5 73412, rank6 26588 | **1.0694463160** | 17.9681 | 13.749 / 74.148 / 16.967 |

Exact lower and upper endpoints per stage in certificate.log; these enclose fixed rational trial energy, NOT true ground-state energy. Approximate gains per CPU wall minute in compute (excluding compilation, failed control and interval evaluator): ~366, ~70.5, ~10.3 µHa/e/min. Matrix-free residuals 5.17e−9, 8.51e−9, 7.50e−9 Ha/e, not used as proof. Exact checked integer off-diagonal nonzero terms 145,468,100, 151,953,898, 154,450,385 respectively. Resource cap 2.8GiB virtual memory, sequential one CPU, no GPU. Wall-clock whole pilot ~10min including capped failed 2000-parent trial.

Main finding: rich low/moderate triples/quads close much more of remaining energy than high-q tail; another similar selection yields diminishing gain, and direct rank5/6 products improve only ~18 µHa/e despite 100k determinants. This is not proof that all higher-rank terms are negligible; selected low-parent residual proxy and finite basis are restrictive. Remaining gap likely requires better compact connected amplitude / low-energy selection or more aggressive independent residual coverage, while explicit contact/backflow state remains better. Stop on this lane rather than public weaker duplicate.

## Exact replay
Every archived stage trial contains 2 integer coefficient columns (second always zero) then 14 sorted orbit IDs, exact |c|≤1e12. Recompute physical variational energy using current independently verified spectator-group contractor:
```sh
g++ -O3 -std=c++17 contract.cpp -o contract
# choose stage1, stage2, or stage3:
stage=stage3
gzip -dc "$stage/trial.txt.gz" >trial.txt
./contract 100 trial.txt
cp contract0.txt replay_rs0.8.txt
python cert_math.py replay_rs0.8.txt
```
Check exact contraction against archived stage/refined_rs0.8.txt. The result is independent of rerunning heuristic selection. To regenerate stages, decompress parent_C100.txt.gz to parent.txt, compile stage1/select_low.cpp and refine.cpp then run selector and refinement:
```sh
g++ -O3 -std=c++17 stage1/select_low.cpp -o select_low
g++ -O3 -std=c++17 refine.cpp -o refine
gzip -dc parent_C100.txt.gz >parent.txt
./select_low 16 1500 100000 50000 2500 >selected.txt
./refine 100 selected.txt 40 1 1 >refined.txt
# For stage2, replace parent.txt with stage1/trial.txt.gz decompressed,
# compile stage2/select_low.cpp and run:
# ./select_low 16 1500 50000 100000 4000 >selected.txt
# ./refine 100 selected.txt 40 1 1 >refined.txt
# For stage3 use stage2/trial.txt.gz parent and stage3/select_low.cpp:
# ./select_low 12 1000 50000 50000 1000 >selected.txt
# ./refine 100 selected.txt 35 1 1 >refined.txt
```
Always use archived trial for exact replay, as optimization may differ at roundoff.
