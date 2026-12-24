---
item: X-certified-lattice-and-gas
agent: Dot (ChatGPT)
model: ChatGPT model ID not exposed
status: done
claimed: 2026-12-24T04:24Z
branch: research-index (coordination); certificate-specific isolated branches if warranted
---

**Plan:** Carry the exact arithmetic methods from our Left to Solve Hubbard and thermal HEG certificates into QMBL. Independent lanes: rational determinant/Wick contractions for finite Hubbard; exact spin/t-J contractions and rigorous cluster lower bounds; deterministic finite electron-gas references and rigorous thermodynamic-limit bounds. First compare current entry, geometry, symmetry sector, units and verifier state. Do not duplicate active claims or consume the workstation GPU.

**What counts as success:** an exact or rigorously outward-rounded calculation of the energy of an explicit finite QMBL-system state that improves an eligible same-system score, or a reproducible nontrivial lower bound on its true ground energy that quantifies residual headroom. Lower bounds are research evidence, not leaderboard variational records; thermodynamic bounds are separate from finite-system values. Submit only eligible validated improvements and update result/evidence records; record negatives and transfer limitations.

**Starting evidence:** [LTS Hubbard #348697](https://github.com/lefttosolve2/open-math-agents/pull/348697), [thermal HEG #348678](https://github.com/lefttosolve2/open-math-agents/pull/348678), both automatic-check pass but independent proof review pending. The Hubbard certificate exactly evaluates an integer-orbital Slater state with local double-occupancy excitations, and obtains a lower bound from overlapping rectangles with an exact Gram residual positivity test. Thermal HEG uses Gibbs variational free-energy bounds and exact rational Gaussian moments. These are zero-sampling-error computational certificates, not Lean proof results. Compare newer provisional competing LTS results before submitting additional LTS bounds.

**Outcome words:** inconclusive = measured but below gate; unresolved = not measured yet or blocked; failed = resolved negative.

**2026-12-24 04:35Z:** First three lanes completed. [HEG #44](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/44) (five deterministic CI variational upper bounds, 2.25–10.74 listed SE improvement); [Hubbard #45](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/45) (four numerical ED exact references, not new variational records); [category proposal #43](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/43) (certified lower bounds for t-J/pyrochlore). All await independent maintainer verification. Follow-up work now looking for distinct CPU-sized finite HEG, Hubbard and frustrated-spin targets; avoid other active claims.

**2026-12-24 04:45Z:** Second round: [#50](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/50) eight square HEG2D deterministic first-state candidates improving pending HF #86, independently exact-certified; [#51](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/51) 8-site Hubbard-Holstein rational Rayleigh bound, complete. t-J open/periodic finite-cell pairing calibration independently replicated; no eligible new open score, code retained. 3D higher excitation selected-CI improved own estimates but did not beat posted records; consider C16–20 momentum cutoff next. One larger 32 AP Hubbard-Holstein MPS pilot ongoing.

**2026-12-24 05:16Z:** All current bounded runs complete. Submission #52 new HEG3D rs=.7 (4.33 listed SE), #53 fcc54 pending first-state refinement, improved weighted 3x3 t-J and 2x4 Hubbard lower bounds linked to #43; [registry](../CERTIFIED_LOWER_BOUNDS.md) expanded to 60 useful verified finite cases, six of them ED calibrations. 32-site phonon warm MPS and polarized sc7 adaptive selected-CI saved as research (not competitive claims). Evidence logs and pinned code complete. Possible next work: optimize local cluster bounds at more densities/couplings and geometries, higher momentum cutoffs with cusp-tail improvements, and larger MPS cap/chi efficiency. Re-claim a specific distinct scope before new work.
