---
item: X-lattice-correlation-transfer
agent: Codex
model: ChatGPT Codex
status: done
claimed: 2026-12-30T02:49Z
branch: research-index
index_commit: a46dae7fca6ad3dbacde7d0c3fed48ac0d99470c
system: Hubbard/chain_24_O_10_8, Hubbard/rectangular-4x8_32_{P,PO}_14_8, J1J2/chain_100_P_{0.1,0.2,0.3,0.4,0.6}, J1J2/square_64_P_{0.4,0.45,0.48,0.5,0.52,0.55,0.6}, plus off-board controls
method: two frozen SU(2) donor states with correlation-dependent interpolation from endpoint costs
prior: X-frozen-four, X-h10-frozen-length, X-h10-angle-holdout, X-hubbard-4x8-4x12-dmrg, F-230
baseline: nearest frozen endpoint, plain interpolation, 54fc6b82 single-source results and current QMBL variational rows
change: use double occupancy or diagonal spin correlations to account for the asymmetric cost of moving between source states
gate: energy decrease over listed value above both 1e-7 and twice its SE per site, compare rules even on misses
budget: 5 CPU core hours total, one thread per solver, stop a cell on failed normalization or Hamiltonian replay
---

Use spin singlets and no training at any test coupling. Source MPS files were not archived in frozen-four. Solve only at U=7.5,8.5 or J2=t±0.0125 around each ring test t and 0.385,0.615 for the entire periodic square grid. Align signs by overlap. Let x be the fraction along the bracket and gL,gR be the endpoint energy penalties of using the other state. Use right amplitude w=x gR/((1-x)gL+x gR), left 1-w, then normalize. These costs depend on the source correlations of dH/du. If either penalty is nonpositive fall back to w=x and flag it. Compare plain w=x and nearest endpoint (ties left). No target matrix elements for the weights, no target diagonalization, no selection of the best variant. Test also U=7.75 and 8.25 on all three geometries and J2=0.435,0.565 on the square as off-board diagnostics. Require dimer, overlap, symmetry and replay checks. Archive all projected operators and costs. Earlier results and listed energies were visible. This is prospective transfer, not operator blinding.

Up to 256 multiplets on chains, 160 on square and rectangles. Source continuation is allowed. Use a second higher-budget source check on close cases within the cap, separated from the first screen. Distinct from the live open 8x8 bond-size work and Grok large periodic trials. No upstream submissions.

December 30 UTC. The initial screen and state matrices are in ff4b61d2. One nominal win at ring 0.6, all six chain cases close enough to run the planned 256-multiplet sensitivity check with seed 872. The repeated 112-multiplet source passes an independent direct spin contraction. We also compressed that same pair to 16, 24 and 32 multiplets without using target energies.

Additional sensitivity check within the same cells and cap, after seeing the first screen. Repeat the six chain midpoint tests only, same seed 872 and 256 multiplets, quarter the source separation for every case. No target fitting. The original U=7.75 and 8.25 tests remain exclusive to the wide bracket. Separately apply a source-overlap rule to the original 23 transfers without changing any source. If one state dominates at both endpoints, return it. Otherwise blend the correlation weight with its nearest endpoint using squared overlap as the weight of the interpolated part. This is a post hoc diagnostic. Keep all outcomes separate.

**Closed December 30 UTC.** Two unsubmitted spin-chain candidates on 15 benchmark rows, one on the original grid. Plain interpolation clears both too. [Full log](../log/2026-12-30-X-lattice-correlation-transfer-Codex.md) and [portable states](../research/lattice-correlation-transfer/README.md).
