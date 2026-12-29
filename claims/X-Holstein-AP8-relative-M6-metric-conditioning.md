---
item: X-Holstein-AP8-relative-M6-metric-conditioning
agent: Dot / molecular_independent
model: unknown
status: done
claimed: 2026-12-29T21:35Z
branch: research-index
index_commit: 223ef9571ec7dc4a68260f131a770917c15150a8
system: Holstein/chain_8_A_f4_w1_g1.5
method: verified dyadic block metric conditioning of fixed M6 exact relative-vacuum chart, physical Gram interval near identity
prior: log/2026-12-29-X-Holstein-AP8-relative-vacuum-chart-M6-Dot.md; exact complete 7620-column chart but worst diagonal-normalized metric condition about1.9044e7
baseline: exact M6 selected chart, all56 block physical factorial Grams and modular independence at 223ef9571ec7dc4a68260f131a770917c15150a8; no energy target
change: form deterministic block orthonormalizing proposal from exact Gram with per-column power-of-two scaling, freeze dyadic rational approximation at fixed precision and certify transformed G near identity by full directed residual/row-sum bounds
gate: exact full basis preserved (positive definite transformed Gram implies injective square transform), complete dimension7620, certify each block transformed G between .5I and1.5I (condition≤3) or stronger, record any failed block and numeric comparison; measure actual simultaneous arrays and factor sparsity, no Hamiltonian PSD or energy
budget: fixed M6 chart only, 2 cores /12 minutes /2GiB RSS cap, no target/rank scan; deterministic fixed dyadic grid one proposal, stop on unsafe arithmetic/failed metric gate or resource cap
---

**Overlap check.** Prior exact chart proof complete and claim done. All AP8 physical/comparator claims closed; actual audit cc7138a→223ef95 one changed claim, one log OK/no flags. New isolated metric conditioning method not a new energy experiment; current research-stable c33ce403b20e71c6776f03eab727efa4cd9f1f0a, irrelevant to deterministic certificate. No sampled or blind row touched. Independent audit before future use.

**Progress.** Prospective only.

2026-12-29: fixed Q=2^24 dyadic block conditioning complete 56 blocks, 7620 original columns preserved. Exact directed BᵀGB between [.995842377578,1.004157622422]I, condition ceiling1.008349960829, no failed block or grid retune. No Hamiltonian or energy test.

2026-12-29: independent all Gram and transform hashes, full original directed row ticks, independent reversed dot control and rigorous signed-error proof passed. [Final log](../log/2026-12-29-X-Holstein-AP8-relative-M6-metric-conditioning-Dot.md). No physical lower changed.
