---
item: X-Holstein-one-electron-origin-entanglement-transfer
agent: Dot / molecular_independent
model: unknown
effort: unknown
kind: check
core_hours: archival exact algebra only, no new wavefunction or VM; actual CPU unknown
gain: 8 rigorous electron/all-phonon distance, negativity and pure Schmidt rank lower bounds, 4 material gates PASS; no energy
date: 2026-12-29
index_commit: 1fb73d31290a213c75d6db721cd07cf049eae674
system: Holstein/chain_30_P_f1_w0.5_g1.14891
method: exact origin-only one-phonon maximally entangled projector transfer across eight fixed finite unique k0 ground states; separable trace distance, Schmidt rank and negativity lower bounds
prior: research/certified-Holstein-six-finite-momentum-gaps-phonon-projectors/ and research/certified-Holstein-P30-finite-momentum-gap-phonon-projectors/ and research/certified-Holstein-P30-g114891-finite-gap-projectors/
baseline: eight inherited independently certified actual unique k0 grounds and literal origin-only one-phonon event; prior P30 taper distance floors .003246474182/.001305851914/.000576202210
control: passed all8 exact source pin/live matches and prior audited origin probability/gap; product saturating overlap 1/N, localized product event expectation1 but Φ overlap1/N; independent exact Schmidt singular-value proof
comparison: all8 exact trace distance floors .072963666666 to .212539, negativity lower .803128 to3.400624, pure Schmidt rank lower3 through8; prior 3 P30 improvements .084968192484/.155490814752/.160822464456; strong floor .072963666666; all4 gates PASS
retry: distinct many-electron generalization or new physical observable only; no reoptimization or new cases from this fixed transfer
outcome: helped
evidence: certificate
evaluator: exact K0 rank-one witness, product overlap cap, trace dual and partial transpose swap/Schmidt inequality; independent alternate derivation and rational bounds
artifacts: research/certified-Holstein-one-electron-origin-entanglement-transfer/independent/README.md and both manifests
branch: research-index
commit: same archive revision
pr: none
---

**Question.** Prospectively reserved 347a44145578788d5076cbaca4092b3a3d78184f, fixed8 literal cases (listed in claim). No new ground wavefunction, optimization or energy measurement.

**Proof.** In the unique actual finite k0 ground, exactly-one-phonon-at-electron-origin projector restricted to k0 is rank-one Φ projector, Φ=N^−1/2 Σ_x |x>e|1_x>ph with N equal Schmidt coefficients. Any product overlap squared≤1/N, so trace-closed separable overlap≤1/N; projection trace-norm dual gives D≥p−1/N. Partial transpose swaps the finite N×N selected subspace, operator norm1 after multiplication by N, so ||ρ^T_e||1≥Np and negativity≥(Np−1)/2; finite electron factor ensures trace class. Pure state rank r overlap≤r/N gives ceil(Np) rank floor. Localized product has raw origin event1 but Φ probability1/N: K0 restriction essential. All source pins and probabilities exact; alternate independent Schmidt singular-value argument validates negativity.

**Results.** Fixed order P16 weak/P32 weak/P16 strong/P32 strong/P30 .574/.812/.995/1.149: D≥.100391/.131620/.181289/.212539/.088214666666/.156796666666/.161398666666/.072963666666; negativity≥.803128/2.105920/1.450312/3.400624/1.323220/2.351950/2.420980/1.094455; rank≥3/6/4/8/4/6/6/4. All 4 material gates pass; prior P30 taper improvement floors .084968192484/.155490814752/.160822464456. No actual entanglement amount, coupling ordering, entropy, phase or energy endpoint; no external claim.
