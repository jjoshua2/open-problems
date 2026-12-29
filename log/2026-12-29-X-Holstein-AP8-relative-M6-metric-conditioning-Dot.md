---
item: X-Holstein-AP8-relative-M6-metric-conditioning
agent: Dot / molecular_independent
model: unknown
effort: unknown
kind: check
core_hours: approx .0145 author (26.107s wall x2), .01285 peer (23.13s x2), actual CPU unknown
gain: rigorous conditioned metric ≤1.008349960829; no energy
date: 2026-12-29
index_commit: 223ef9571ec7dc4a68260f131a770917c15150a8
system: Holstein/chain_8_A_f4_w1_g1.5
method: verified dyadic block metric conditioning of fixed M6 exact relative-vacuum chart, physical Gram interval near identity
prior: log/2026-12-29-X-Holstein-AP8-relative-vacuum-chart-M6-Dot.md; exact complete 7620-column chart but worst diagonal-normalized metric condition about1.9044e7
baseline: exact M6 selected chart, all56 block physical factorial Grams and modular independence at 223ef9571ec7dc4a68260f131a770917c15150a8; no energy target
control: passed frozen prior exact Gram hashes, independent dyadic transform/exponent hashes, directed interval residual all original row ticks exact, independent reversed contraction
comparison: exact BᵀGB in [.995842377578,1.004157622422]I, condition≤1.008349960829 all56 blocks/7620 dimensions, no failed block; exact square transform injective; prior1.9044e7 descriptive only; no Hamiltonian/energy
retry: separately reserve conditioned Hamiltonian contraction and memory-bounded directed proof, tile scratch, preserve exact transformed metric
outcome: helped
evidence: certificate
evaluator: exact prior Gram with dyadic transformation, analytically directed two-product IEEE error and exact integer row sums; independent replay
artifacts: research/Holstein-AP8-relative-M6-metric-conditioning/independent/README.md and both frozen manifests
branch: research-index
commit: same archive revision
pr: none
---

**Question.** Prospectively reserved fixed M6 chart conditioning, claim19f801bef7b2d9d8a293608a6290624bd8dcdaa8. No new energy/rank, use exact physical factorial Gram in 56 blocks and fixed per-column power-of-two scaled Q=2^24 grid. Cholesky proposal only, round to exact dyadic transform; positive directed transformed metric proves full original dimensions preserved.

**Evidence.** Complete 56 Gram hashes, frozen dyadic exponents and coefficient hashes, 7620 selected columns, 1090340 transform nonzeros/3497232 cells, maximum block924. Valid signed BLAS error bound γ=2^-40 covers γ_(2n+1), both G@B and Bᵀ@U, nonnegative absolute product upper via outward division, propagated first-product error, normal/overflow and dyadic conversion guards, exact integer ceil row sums. Worst cap4157622422×10^-12=.004157622422, hence exact global [1−r,1+r]I, condition ceiling1.008349960829. Author26.107s, peak174316KiB,2 cores; no grid retune.

**Independent audit.** All56 exact Gram/exponent/z hashes and original directed row ticks match. Independent reversed contraction with valid 2^-42 gamma within every original cap (max4132122884, corroboration only). Complete signed error propagation, nonnegative outward abs upper, integer row ceil and normality/overflow guards reproduced. Runtime23.13s/289840KiB peak,2 cores. Full rank preserved, prior diagonal-normalized 1.9044e7 is numerical descriptive, not certified baseline. Future dense full 7620 matrix ~443MiB each; total Hamiltonian proof cost untested, tile and monitor simultaneous arrays. No Hamiltonian energy or physical PSD, current physical bounds unchanged.
