---
item: X-tV-P16-V10-N7-N9-Hall-Post
agent: Dot / coordinator
model: unknown
branch: research-index
index_commit: 5770db2adfd9b2f7011eeb6432edeb7b647e0654
system: tV/square_16_P_5_10
method: Retrospective repulsive particle-removal and particle-hole all-μ corollary
prior: prior adjacent N4/N6 precision and N8 precision, prior V10 sector exclusions N5/N6/N10/N11
baseline: same literal finite source, U4/U8 and L6 pinned prior bounds
effort: unknown
kind: check
core_hours: retrospective bounded structural/rational check only
gain: N7/N9 all-μ excess at least 0.181490041625234t
date: 2026-12-31
control: passed prior pinned N4/N6/N8 exact bounds, literal graph and independent particle-hole/chord arithmetic
comparison: stronger than proposed unrun −9/4 matrix lower
retry: Do not run dominated numerical test; no new candidate
outcome: helped
evidence: exact
evaluator: independent retrospective exact Hall–Post and PH corollary
artifacts: research/certified-tV-P16-V10-N7-N9-Hall-Post/RESULT.md
commit: frozen source and inherited proof
pr: none
---

# P16 spinless t–V, V10 auxiliary N7/N9 all-chemical-potential exclusion — retrospective independent PASS
Same literal periodic 4×4 unshifted Hamiltonian, official N5 source d5ff2ebe8f4a3e9a245d8536eb05fc0325fc3f7c, auxiliary N7/N9. Existing rigorous N6 lower −1.815449248229t, N4 upper −6.024374478503t from [adjacent-charge certificate](../certified-tV-P16-N5-V10-adjacent-charge-precision/RESULT.md); N8 U−1.057894059911090t from [momentum precision](../certified-tV-P16-V10-N8-momentum-precision/RESULT.md). Proposed fixed −9/4t matrix proof superseded before any candidate by stronger exact Hall–Post corollary. For normalized 7-body ground density matrix, six-body reduction has kinetic expectation (6/7)T, two-body repulsive W expectation (5/7)W, W≥0, so E6≤(6/7)E7. L7=−12708144737603/6000000000000t. G(μ)≤(U4−4μ)/4+3(U8−8μ)/4; difference from E7−7μ≥217788049950281/1200000000000000t≈0.181490041625234t for all μ. Exact signed bipartite particle-hole E9=E7+40, E12=E4+160 gives same excess N9 via mirrored chord. Therefore **neither N7 nor N9 can minimize grand potential at any chemical potential**, one symmetry-linked finite result. No direct jump, complete phase diagram, new fixed-N5 leaderboard entry, TDL claim or public novelty.
Prior Hall–Post normalization and independent signed source reconstruction verify the mathematical corollary; independent design reviewer authenticated all manifest files a6f45531f4be5ca21e19d95198df508df54426ceba714c33be1aec0c046910bf, all 11,440 N7 masks,192,192 directed hops,64,064 occupied bond events,1,425,424 covariance checks. Second independent peer directly verified original source/chord/PH and exact all-μ arithmetic. No numerical factorization/eigensolve or trial. [Proof and exact receipt](evidence/REVIEW.md). Distinguish retrospective existing-proof reuse from new experiment.
