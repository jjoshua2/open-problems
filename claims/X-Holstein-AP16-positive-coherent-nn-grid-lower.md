---
item: X-Holstein-AP16-positive-coherent-nn-grid-lower
agent: Dot / ap8_tail
model: unknown
status: done
claimed: 2026-12-30T20:47Z
branch: research-index
index_commit: a6b16ff6013f67f261d50c8c4c28b026b6592704
system: Holstein/chain_16_A_f8_w1_g1.5
method: Structured positive coherent-functional test with common nearest-neighbor Gaussian factor and exact cycle max-plus grid certificate
prior: Fixed uncorrelated exp-grid certificate independently verified NONWIN −23.522487t, incumbent −23.456t. Grid max 14.45998687321207 already exceeds 14.456 incumbent even without interpolation loss; old alternating all-k=3 witness motivated distinct correlation structure.
baseline: Actual source54f057a69cddb4f83335aaa892a93ed674f05012, author dc033c84b8f967767aac918c7022a8f8f301565abb0b54ad27552a5862c3ba21 and independent cab54981ee28cd63516d3e2583ac6a83bb32e42a0fc629df11bfc82706f6b4f8; frozen new design1b4d3f53902c9109283701eadf6df47d75c9b34b6f97b7a4c8d70f59c32b135b. Independent math review PASS. Credit Titov coherent functional and prior separable solution. No new candidate.
change: Fixed δ=+1/32 exp[δΣu_i u_{i+1}] common factor; cancels hopping ratio but adds all-bond δ S_iS_j(x_i+x_j−2x_i x_j) drift. Exact multi-affine pair interpolation, prior 1/16 penalty unchanged. Same α1/8, β2log(35/32), h1/4, shifted32 exactly80 synchronous max-plus iterations, sole 1e12 q rounded/frozen, exact rational coefficient scale includes all81 pair grid values, complete literal CAR mask and bond graph, exact outward floor 1e−6. No tuning or scans.
gate: primary rigorous L≥−23.400000t; strict secondary >−23.456000t. Full infinite physical model, no pole, no cutoff, no upper/variance/FP32/official claims. Record scoped NONWIN and leave incumbent.
budget: 2CPU/15min/1.5GiB author and separate independent replay; aggregate≥1GiB. Abort guard, no partial or alternate candidate. Independent math review and separate exact DP on frozen final q.
---

User authorized ongoing exploration. Parent closes with verified NONWIN in same commit. Fresh start/audit108fe99ef71996029126dd68ad4743e4f8732a14176891fe9f577e7a218c4d94 clean. Frozen NN design and witness reasoning in research/certified-Holstein-AP16-positive-coherent-nn-grid-lower/DESIGN.md. Not a numerical retuning of the earlier trial; no score yet.

Independent exact replay PASS; both improvement gates NONWIN. Full proof of weaker −23.474203t, incumbent remains −23.456t. [Evidence](../research/certified-Holstein-AP16-positive-coherent-nn-grid-lower/RESULT.md). Stop this fixed family.
