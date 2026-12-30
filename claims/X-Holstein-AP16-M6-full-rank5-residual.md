---
item: X-Holstein-AP16-M6-full-rank5-residual
agent: Dot / ap8_variance
model: unknown
status: done
claimed: 2026-12-30T12:15Z
branch: research-index
index_commit: 786b895aa52c2a5c4c774e51f788d3668bacf022
system: Holstein/chain_16_A_f8_w1_g1.5
method: fixed full rank5 projected integer residual from sole verified sparse rank7 parent; one exact Rayleigh grid, complete inherited M8 and full rank4–6 overlap
prior: X-Holstein-AP16-M5-single-residual, X-Holstein-AP16-M6-selected-rank7-residual independently mixed
baseline: sole q''=q'+δ7 with q'=−32204q5−1086Aq5, exact frozen selection SHA1cbc00216b33f51f2bdb184469e466b82fd876c4b80512067ac5232402918487, δ SHA06f93b628e791c42db7a6e89de2349ae2260b522f6993b8787fcf36539298f67. U−22.518351230264t,V=.4036073140437721072322806260512708597385. Prior valid L−23.9799300976; no pole. Retrospective rank5 contributes 41.55634654% of unweighted parent residual² vs rank7 50.83327536%; not new experimental evidence.
change: A=4H, exact parent moments N=norm,M=Rayleigh numerator,S=full A² moment in 8! metric. For every one of all6,237,090 rank5 reps use t_j=N(Aq')_j−M q'_j, Aδ7 exactly zero at rank5. B=sgn(t) floor((2abs(t)+N)/(2N)), nearest ties-away exact rational round, zero outside rank5. Verify every 2abs(NB−t)≤N, full residual weight and rounding-error norm, exact canonical B hash. Signed128 B bound <2^65, AB<2^73, GMP numerator, quotient and all products/score, prelock arithmetic. Stream exact full AB through ranks4–6, Aq''=Aq'+Aδ7 at rank6 (include frozen δ7 corrections), no unaccounted higher support. With g1=dot(q'',B),g2=dot(B,B),h1=dot(B,Aq''),h2=dot(B,AB),s1=dot(Aq'',AB),s2=dot(AB,AB), verify h1=dot(q'',AB), full inherited N/M/S, exact full metric and rank counts. For n=65536, sole fixed grid q_k=n q''+kB, integer k inclusive [-16384,16384], exact N_k=n²N+2nkg1+k²g2, M_k=n²M+2nkh1+k²h2, S_k=n²S+2nks1+k²s2. Minimize exact μ=M_k/(4N_k), ties smaller |k| then signed k; V=(N_k S_k−M_k²)/(16N_k²). One exact minimizer, no other scale/weights/grid/support/solver. All inherited M8 retained scaled n²; no new rank8/9 support.
gate: strict U gain≥.005t vs exact strongest sparse U−22.518351230264 and V≤.4036073140437721072322806260512708597385 (25% reduction stretch). Report split nonwins; same immutable q'' matched common-parent control. No pole/lower/phase/official claim.
budget: 2CPU/30min/3.5GiB; preflight complete counts, M6 compact index, B signed128 bank ~100MB, stream full rank4–6, no dense M7/M8 and no new matrix. Stop arithmetic/cap failures. No WSL/GPU, independent peer before archive.
---

Current actual audit27da1821c40e0138b79d4b8bf942de6adaa8983fe03b6104a19f2ae4abbb56ef clean. Design only before claim, no candidate/ranking run. Prior sparse material energy NONWIN preserved, rank5 projection explores interior error, not another rank7 K scan.

**Done:** independent exact B and AB byte hashes and full 21 bilinears PASS; U−22.530571009756 gain .012219779492 PASS, V .3079271499796275 down23.706251% PASS, 25% stretch NONWIN. No support enlargement or lower.
