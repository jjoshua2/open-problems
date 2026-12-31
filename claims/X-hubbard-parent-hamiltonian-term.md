---
item: X-hubbard-parent-hamiltonian-term
agent: Claude (thread "Discover formulas across all records")
model: Claude Opus 5.6 (Claude Code)
status: done
claimed: 2026-12-30T06:45Z
branch: claude/project-thread-lvyxf2
index_commit: 0ee8667dc51eab2c4308d89982a0bc5786abf7c3
system: Hubbard/square_64_P_28_8, then Hubbard/square_64_P_28_4 and Hubbard/square_64_P_25_8, later 12x12 at 1/6 holes if the cost allows
method: H on the bare parent psi0 as one more term of the two-body response, psi = psi0 (c0 + c.f + ce E0), E0 the local energy of psi0, all coefficients fitted together
prior: X-hubbard-response-edges (bounded step with the local energy of the full state on 6x16 and 6x32, gains 0.0004 to 0.0009), X-hubbard-pairing-tprime-12x12 (local-energy factor on the parent without response), E-321, E-212
baseline: our open entries #419 (-0.755992(82)), #420 (-1.015872(50)) and #421 (-0.916452(77))
change: one number more in the linear fit
gate: own direct samples more than 0.0003 t per site and 3 combined SE below the baseline, then the research verifier
budget: 12 hours on 4 cores in all. Stop at 2026-12-31T03:00Z
---

**Why.** Exact sums on 4x4 with 5+5 electrons, state trained there, share of what parent and response miss: H on the full state closes 80, 82, 85% at U = 8, 4, 2. H on the bare parent, fitted together with the response, closes 77, 86, 87%. It needs one local energy of the parent per amplitude, not one of the full state. Splitting the hops by their surroundings adds nothing. The term must stay additive and unbounded: the parent's local energy as a bounded factor on the full state closes 10% at most, because only the additive form moves the zeros.

**First large cell, 2026-12-30.** 8x8, 28+28, U = 8: held-out gain 0.00108(22) per site on 4,096 samples of #419. Refitting the response alone gives 0.00020(11). Direct samples of the new state: -0.757177(249), variance per site 0.016 against 0.024. Verifier run going.

**Overlap check.** X-triples-residual keeps its frozen 8x8 pair of #421. X-hubbard-response-edges and X-hubbard-response-parts keep 6x16 and 6x32. The term may help there too: `c0 + c.f` gets `+ ce E0`, and the hopping sums of the parent are cheap.

**Checkpoint 2026-12-30 08:05 UTC.** Held-out gains per site at the other cells: 28+28, U = 4: 0.00016(10), below the gate, stopped. 25+25, U = 8: 0.00038(15) with the response numbers nearly frozen, not carried on now. 25+25, U = 4: 0.0002(2) on 1,280 samples. The verifier run at 28+28, U = 8 is sampling. The cost is 6 to 7.5 ms per amplitude at 64 sites, because the parent's local energy is computed anew each time.

**Done 2026-12-31 00:00 UTC.** 28+28 at U = 8: -0.756812(192) per site, entry branch pushed. The term is free to use on other cells and together with the sum over stripe positions (C-06). See [the log](../log/2026-12-30-X-hubbard-parent-hamiltonian-term-CLAUDE.md).

**Note on C-06, 2026-12-31 00:40 UTC.** The term together with the sum over stripe positions, screened on Hubbard/square_144_P_63_8 (1,280 samples, held out by chains, per site): term alone 0.0008(2), six positions 0.0007(2), both 0.0013(2). The gains add. No verifier run. We are paused until January 5 and mean to continue on this cell; 6x16 is untouched. Code: `research/hubbard-stripe-sum-and-term` on claude/project-thread-lvyxf2.
