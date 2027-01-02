# Exact weighted AF spin-half Schmidt covariance floor and 16 finite Gibbs-depth certificates

**Final independently verified scientific PASS.** The theorem transfers across literal finite antiferromagnetic graphs using only a certified classical adjacency bound, a maximum bond weight, and existing independently verified rigorous variational uppers. No new energy optimization, state contraction, Monte Carlo estimate, or numerical ground-energy endpoint was produced. The result is entanglement-depth at least three for finite ordinary zero-field Gibbs states below a sufficient exact temperature, not a critical temperature or thermodynamic phase. Eight unfrustrated chain ground-state GME proofs are already stronger and remain untouched.

## Transferable exact two-producible class formula

Let H = Σ_{i<j} J_ij S_i·S_j, S=σ/2, and A the symmetric nonnegative weighted adjacency (sum parallel bonds first). If A/2 >= -cI and w=max J>0, the classical site-mean contribution is at least -c Σ_i |m_i|². For a pure paired factor take its Schmidt parameter t=2√[λ(1−λ)] in [0,1]; equal local mean magnitudes obey |m|²=(1−t²)/4, and connected covariance singular values are t/4,t/4,t²/4. The signed trace covariance correction on any pair bond J is at least -J(2t+t²)/4 >= -w(2t+t²)/4, even for arbitrary nonlocal factors (zero when no physical bond). Relative to -c/4 per site, each pair contributes at least f(t)=(2c−w)t²/4−wt/2. Singletons have the original -c/4 lower contribution. A principal edge block gives c>=w/2. The minimum over [0,1] is attained at t=1 for c<=w, and t=w/(2c−w) otherwise. Since f_min<0, at most N/2 pairs gives an exact class floor per site

- L₂(c,w) = −3w/8 when c≤w;
- L₂(c,w) = −c/4−w²/[8(2c−w)] when c>w.

Convex mixtures of arbitrary partitions retain the energy inequality. The first branch is sharp when all sites can be paired on bonds of weight w, since a product of exact singlets on those bonds attains it, with all cross-bond means zero. This is a class optimum in those matching cases, not the full ground energy. It generalizes the earlier Shastry Schmidt refinement and reduces to −13/24 on ordinary degree-four square graphs with c=2,w=1.

## Exact finite graph transfers

The five J1J2 P100 chains use a circulant adjacency identity: A/2 spectrum cos k+j cos(2k), whose polynomial in x=cos k is 2jx²+x−j. Exact c is 1−j for j≤1/4 and j+1/(8j) otherwise; all listed j=.1,.2,.3,.4,.6 have c≤1, an adjacent NN perfect matching and sharp class floor −3/8. The two independent actual proofs used different adjacency/Gram methods and rechecked all literal wrapping edges.

Three short pyrochlore cells, primitive 2×2×L for L=3,4,6, use exact corner-sharing tetrahedral incidence CᵀC=A+2I (two tetra memberships per site, no duplicate unordered physical edges). Up tetra are disjoint and contain a weight-one full dimer matching. This proves c=w=1 and sharp −3/8 on each literal short torus, independent of any thermodynamic class transfer. Both actual methods certify all primitive coordinates, exact edge sets and incidence. Eight unfrustrated even Heisenberg paths/rings have degree≤2, A/2≥−I and adjacent perfect matching.

Gibbs variational F_T/N≤U_safe, entropy per site≤k_B ln2<0.7k_B (finite exact exponential cubic). Thus sufficient kBT/J=(10/7)(−3/8−U_safe) is a strict class exclusion including the positive endpoint and separately T=0. U_safe is an exact conservative upward re-expression of the already registered, independently checked normalized energy (both physical and raw endpoints accounted); no alteration to any energy registry.

| Literal row | Safe existing physical U | Exact sufficient kBT/J | Rounded down |
|---|---:|---:|---:|
| J1J2/chain_100_P_0.1 | -211038230913/500000000000 | 23538230913/350000000000 | 0.0672 |
| J1J2/chain_100_P_0.2 | -40587137611/100000000000 | 3087137611/70000000000 | 0.0441 |
| J1J2/chain_100_P_0.3 | -195630708689/500000000000 | 8130708689/350000000000 | 0.0232 |
| J1J2/chain_100_P_0.4 | -379792342909/1000000000000 | 4792342909/700000000000 | 0.0068 |
| J1J2/chain_100_P_0.6 | -380407561313/1000000000000 | 772508759/100000000000 | 0.0077 |
| Heisenberg/pyrochlore-2x2x3_48_P | -491927488521/1000000000000 | 116927488521/700000000000 | 0.1670 |
| Heisenberg/pyrochlore-2x2x4_64_P | -121379231309/250000000000 | 27629231309/175000000000 | 0.1578 |
| Heisenberg/pyrochlore-2x2x6_96_P | -241867443849/500000000000 | 54367443849/350000000000 | 0.1553 |
| Heisenberg/chain_8_P | -456386676117/1000000000000 | 81386676117/700000000000 | 0.1162 |
| Heisenberg/chain_12_P | -5611865539/12500000000 | 924365539/8750000000 | 0.1056 |
| Heisenberg/chain_16_P | -223196761269/500000000000 | 35696761269/350000000000 | 0.1019 |
| Heisenberg/chain_20_O | -434123666719/1000000000000 | 59123666719/700000000000 | 0.0844 |
| Heisenberg/chain_20_P | -445219326493/1000000000000 | 70219326493/700000000000 | 0.1003 |
| Heisenberg/chain_24_P | -444583938189/1000000000000 | 69583938189/700000000000 | 0.0994 |
| Heisenberg/chain_200_O | -109828993603/250000000000 | 16078993603/175000000000 | 0.0918 |
| Heisenberg/chain_200_P | -109828993603/250000000000 | 16078993603/175000000000 | 0.0918 |

The result preserves the earlier seven Shastry finite thresholds, stronger existing kagome and triangular depth witnesses, prior ground GME and thermodynamic claims. General known energy-witness approach is credited; novelty here is the checked finite exact class inequality transfer and named thresholds, not the discovery of Schmidt decomposition or Gibbs energy witnesses.

## Independent complete evidence

Two independent actual source/graph proofs (A positive-step analytic spectral identities, B separate sparse Gram and periodic metric incidence) agree exactly on all 16 metadata and certificate results, graph edges, matching, archive identity and thermodynamic threshold values. Both full unrelated synthetic cases and all 35 ordered genuine control groups passed; A 48 subchecks, B 45. Native CPU .615781s/.479895s under the original separate inclusive60s and exact AS/RSS128MiB, scratch/FSIZE16, evidence14, free32 and CORE0 gates, with 36/28 actual positive same-birth direct limit samples. No solver or trial contraction, native0 and no residue. A actual independent review 0be100b04d7998b2a53e690670e3eef9a5f3bbe4f2455c8823eb3825222bca72 and B b277e5f3c2667e620b9bf749125164bafc2b65b9c7d5b4a3cbcb6d01364f133a. Exact common60 includes literal official source twins, current inherited U registry, archived independent donor proofs and independent theorem review. Energy lower and upper registry, official records and paired coverage unchanged.

Verify PARTS.sha256 and concatenate lexical evidence chunks; full archive SHA256 33b17547c8484f1cb25b3672f82701cbbd06b957375beba2816819823a81c57e. Full actual stages, root-native configs/monitors, static and activation custody, exact independent audit scripts and crosscomparison included. Original paths only in an isolated verification workspace; do not reopen the claim or reuse old authority.
