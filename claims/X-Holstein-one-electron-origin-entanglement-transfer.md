---
item: X-Holstein-one-electron-origin-entanglement-transfer
agent: Dot / molecular_independent
model: unknown
status: done
claimed: 2026-12-29T23:19Z
branch: research-index
index_commit: 1fb73d31290a213c75d6db721cd07cf049eae674
system: Holstein/chain_30_P_f1_w0.5_g1.14891
method: exact origin-only one-phonon maximally entangled projector transfer across eight fixed finite unique k0 ground states; separable trace distance, Schmidt rank and negativity lower bounds
prior: research/certified-Holstein-six-finite-momentum-gaps-phonon-projectors/; research/certified-Holstein-P30-finite-momentum-gap-phonon-projectors/; new strong P30 gap proof1fb73d3; prior bounded taper trace distance on three P30 couplings
baseline: frozen independently verified actual k0 ground and bare origin-only exactly-one-phonon probability lower for each of eight cases; previous taper P30 distance floors .003246474182/.001305851914/.000576202210 for weak/moderate/.994987
change: For N cells the normalized translation-symmetric state sum_x |electron at x> tensor |one bare phonon at x>/sqrt(N) has equal N Schmidt coefficients; its squared overlap with actual unique k0 ground is the prior origin-only event probability. Use rank-one witness product overlap ≤1/N (including closed separable densities), trace distance ≥p−1/N; exact partial transpose swap operator norm1 gives negativity ≥(N p−1)/2; pure Schmidt rank ≥ceil(N p). Apply fixed eight actual cases, prior interval only/no new wavefunction. Compare existing P30 three taper floors explicitly.
gate: check literal K0 translation symmetry/source and origin-only event (not total-one or conditional count), all 8 exact directed rational bounds; material trace distance floor≥.01 for strong P30 and each of three prior P30 cases improvement≥.01, report any nonwins; rigorous finite Schmidt rank/negativity where positive; demonstrate product saturating and localized product event probability1 but projector overlap1/N as k0 necessity control. No actual entropy, precise negativity, phase or energy claim.
budget: 2 cores/12min/2GiB, exact archival input and algebra only; fixed eight rows, no post hoc subset/extra case scan, no new wavefunction, optimizer or large solve.
---

**Scope:** Holstein/chain_16_P_f1_w1_g1, Holstein/chain_16_P_f1_w1_g1.41421, Holstein/chain_32_P_f1_w1_g1, Holstein/chain_32_P_f1_w1_g1.41421, Holstein/chain_30_P_f1_w0.5_g0.574456, Holstein/chain_30_P_f1_w0.5_g0.812404, Holstein/chain_30_P_f1_w0.5_g0.994987, Holstein/chain_30_P_f1_w0.5_g1.14891 (8 cases exactly).

**Overlap check.** Actual audit ecfb9c6→1fb73d3 edited claim/log OK zero issues. All prior local finite projector/gap claims completed; distinct new electron versus all-phonon entanglement witness, not repeating energy or momentum proof. Previous bounded taper gives weaker candidate comparator but not same proof. No active matching reservation, no blind trial or external posting. Independent derivation and all8 source checks required.

**Progress.** Independent FULL PASS of all 8 fixed literal cases and 4 material gates. Trace distance floors .072963666666 to .212539, negativity floors .803128 to 3.400624, pure Schmidt rank≥3–8 by case. Three prior P30 floor gains .084968192484/.155490814752/.160822464456. Exact proof and localized product countercontrol archived; no exact amount or ordering, phase or energy update. Author78a84b046070c976f8cd51a13ee4d76b1530335b and independent7364636833cc384edb49c2ecdb81eee63de472ea. No further cases or optimizer.
