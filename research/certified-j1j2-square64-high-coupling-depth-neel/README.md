# Three finite square64 P J1–J2 physical-state results, .8/.9/1

Actual spin-half 8×8 periodic graph, J1=1, physical S·S/site, QMBL Pauli total×256. Sources .8/.65 raw pinned/current matches included, .9/1 from frozen exact 13D energy proof efbc9db4841947a5402fbd84b9a09fec29700675 and independent proof audit 2ac84aa376bef73abb388bc805d9cf892a670821. Required matrices13.json 525cc464063ca126cbab4740feb4b9550fe0d764. No nominal record claims. No TDL or phase inference.

|J2|exact 13D upper per site|arbitrary product-class floor|guaranteed depth|sufficient finite Gibbs T≤|avg diagonal component upper|avg diagonal singlet probability lower|normalized vector Néel-square upper|
|.8|−.518557264074|−.510|4|.012224662|−.008219223698|.274657671096|.158351208573|
|.9|−.582281563607|−.580|7|.003259376|−.047414400574|.392243201724|.112912511075|
|1|−.646159663109|−.6445|7|.002370947|−.064285571601|.442856714805|.094983132595|

Exact finite arbitrary ground-space densities, no symmetry assumed for diagonal *average over all axes and all 128 diagonal bonds*. Negative sign at .8 newly established compared earlier negative signs .9 and1 only; stronger .9/1 compared old −.0038218720/−.0224801048. Old .9/1 macro Neel ceilings .149479933213772/.126672758814026. No Néel/stripe phase absence, VBS, exact entanglement depth or critical temperature. Diagonal local bond reduced singlet population is not a lattice phase.

## Exact energy transfer
All 13 state basis vectors use same frozen q and W'; K_e scale by J numerator or denominator, since each grouped seam is exclusively NN or NNN. With J=.9 integer Hamiltonian 10H_NN+9H_NNN, diagonal basis scaling d=[1,9,10,10,10,10,9,81,1,1,9,9,1] relative to J=1. Verified G(.9)=D G(1) D exactly and all H entries divisible by d_i d_j. Thus H_NNN=10H(1)−D^-1 H(.9) D^-1, H_NN=H(1)−H_NNN in fixed J=1 basis. Compute exact restricted min at J=.8 using H_int=5H_NN+4H_NNN, divide 5*256. Exact rational LDL brackets [−.518557264075,−.518557264074]. All3 exact same actual geometry and fixed space; no interpolation of variational minima. .8 source4a450bef43be63c4a98e860d5a682a235f0a42cb held at official pin8f93cdc52874c5da118c520485f6ce9b5d2eda16 and current. .65 lower source b0492a37fd87907fb20e0b0439523451ea386aac at same pin/current. Prior active lower ledger fetch SHA85e41c60c2d0993d9bc3403efaeeb5c4dd2713ec selects strictly independently recertified SOS-W-STRICT70 floor L(.65)=−102231992549/200000000000; credit Claude source witness, proof line6669 of ledger pinned36da3456c659dd497b697c19a799e0fa5e713abc. Full actual finite coupling comparator excerpt included.

## Arbitrary mixed/disconnected product classes
Reuse mathematically audited prior spectral moment lemma and graph enumeration from research/certified-square-j1j2-spectral-depth. For any local means m_i, A_J Fourier symbol2(x+y)+4Jxy ≥−4max(J,1−J); hence cI+A_J/2 PSD for c=2max(J,1−J)=2J here. Product class energy ≥Σ_C (<H_C>−cΣ_i|m_i|²−Σ_int J_ij m_i·m_j). Local F concave in ρ_C by PSD principal matrix; disconnected BOTH-shell internal graph splits F exactly even for entangled component reductions, local pure lower extends mixed, arbitrary partitions/mixtures covered. Singleton >=−c/4. For pure group ψ, use doubled ψ⊗ψ, Q=(H_C⊗I+I⊗H_C)/2−c Σ S_i⊗S_i−Σ_edges J_ij(S_i⊗S_j+S_j⊗S_i)/2; exact SU2 scalar and copy-swap symmetry, restrict to total Mz=0 (all irreps integer spin) and spin-flip ± within symmetric-copy subspace. All connected induced weighted king graph patterns: 1,2,4,15,45,186 for n=1..6, translation class counts1,4,20,110,638,3832; torus any lift no winding cycle≤6 since period8 and step max1. All extra edges preserved by spanning tree lift. Q−nα strictly PSD exact integer Gram residual with positive row diagonal dominance, int64 Cauchy and overflow guards. 1020 non-singleton blocks: 12 at .8 n2..3, 504 each .9/1 n2..6; singleton analytic. No current subtraction necessary. .8 plain n4..6 failed comparison, screen retained (worst−.52323058/−.51698094/−.53198844 respectively; n5 individually above upper but n4 and6 fail). No claim depth≥5/7 .8. Finite Gibbs E/N≤E0/N+T ln2, ln2<.7; T≤floor((10/7)(class−U),1e−9) ensures strict E<floor. All temperatures sufficient only.

## Correlation and macro cap
For any exact ground at j, E(k)≤E(j)+(k−j)⟨Hdiag⟩ for k=.65<j; use E(k)/N≥L and E(j)/N≤U. Thus average over 2N diagonal bonds and 3 axes Cdiag≤(U−L)/(6(j−k)); singlet mean >=1/4−3Cdiag from P_s=1/4−S·S. Arithmetic directed exact.

Previously independently audited macro Neel lemma at research/certified-square-j1j2-checkerboard-macro-neel/INDEPENDENT_AUDIT.md, original exact rows8d24044add9a1d4fd8a500a76aba50aab17ee8d4, proof independent source 8d24044...; use actual square same sublattice z4, N64. Let t=(s_A+s_B)/N from total sublattice SU2 irreps and A=3/8+(U−L)/(4d), d=j−k. Positive K=H/N−E0/N≥4d(t−A) by prior Pauli-hardcore spectral inequality Hdiag/N≥−1.5+4t. NN changes total sublattice spin by ≤2 (rank one each), interaction norm/N≤1.5, so ground stationary double commutator yields ⟨t³⟩−A⟨t²⟩≤(5*1.5)/(4d*N²). Jensen: v=√⟨t²⟩ obeys v²(v−A)≤rhs. Directed rational root and previous grid point checked, normalized physical vector Néel square ≤ min(v_bound²+2A/N,A/2+2A/N,.25+1/N) from exact angular momentum identity, no SU2 symmetry required; individual axis /3 only if invariant. .8 new upper not compared to stronger possible nominal. Finite limits only.

## Replay
Assertions enabled. `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B depth.py --int` and `python -B physical.py`. Old matrices13.json dependency as above. Rows exact proof; plain_screen.py purely numerical controls. Reference prior six-producible source and independent audit also for reusable graph/PSD theorem; new endpoints require independent review.
- physical.py: 23b03a0cf4c468fa88eb9c0e95af22fcf8924211
- physical_rows.json: 494325ee1560261b73f5827e5c68cacf97732599
- depth.py: d1bf9014122c372905ef17d2749e0aa2436a5300
- depth_rows.json: f4d8e76a09a194eb5e6a66f4fca70b20b4c073f3
- source_0.8.json: 4a450bef43be63c4a98e860d5a682a235f0a42cb
- source_0.65.json: b0492a37fd87907fb20e0b0439523451ea386aac
- active_lower_rows.csv: 7c4c1b4fa8dbea5a728cce0e16af2669eafdeb3c
- plain_screen.py: 84512a81ec7410500ee3ae5b57dadda582579b59
