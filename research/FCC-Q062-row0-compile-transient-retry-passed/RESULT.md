# FCC229 Q062 r_s=30 fixed-row actual independent kinetic/Ewald diagnostic — PASS

The fresh narrow compile-transport retry completed all seven phases and independent terminal review. The earlier actual attempt was stopped by the disappearing compiler temporary file before any target check; its historical nonadmission remains unchanged. The scientific method, state, target row and gates were not changed. The new run checked row 0 of the authorized fixed Q062 229-electron polarized FCC r_s=30 state, no other row or state.

| Quantity | Native (Ha) | Independent analytic (Ha) |
|---|---:|---:|
| Local kinetic | 0.8670349056460801 | 0.8670349056458706 |
| Local Ewald potential | -6.020788925019578 | -6.020788925019563 |
| Local energy | -5.153754019373498 | -5.153754019373692 |
| Local energy per electron | -0.022505476067133177 | -0.022505476067134027 |

Energy disagreement 8.4939333587e-16 Ha/e; kinetic 9.15e-16, Laplacian 1.82e-15, squared gradient 1.07e-17, and potential 6.59e-17 in corresponding per-electron units. Signed log-amplitude matches, max gap 2.51e-12. Independent full analytic derivatives cover all 687 axes; 32 fixed finite-difference shifts check eight selected directions, max coarse/fine difference 1.78e-7 and fine/analytic 8.07e-8 below the preregistered 2e-5 gate. All direct Ewald 26,106 real pair labels, 8,576 reciprocal terms and 342 self labels matched; ideal omitted-tail upper 2.42181077916962e-11 Ha/e (not an enclosure of finite floating-point numerical error). The original control rosters and all resource gates passed, original 600s inclusive single CPU clock closed in 107.220s; no missing phases or reused binary.

**Scope:** single fixed configuration, not a sampled expectation value, a full finite-difference Laplacian, a clean paired VMC remeasurement, or an accepted record. This validates important actual-state pointwise evaluator paths but does not establish the FCC candidate's mean energy or mixing. The four candidate submissions remain in [draft #80](https://github.com/jjoshua2/open-problems/pull/80) pending production verification. No registry energy bound changes.

[Independent terminal review](REVIEW.md), [exact report of receipt checks](REVIEW-RESULT.json), [source/receipt checksums](SOURCE-CUSTODY.json), [four-file manifest](FINAL.sha256) SHA-256 `85d4885e6cb06c9eb4d2dfaf1d2803ca4df590c8ed51ee1f8c147cc792da4a23`. [Earlier independent generic qualification](https://github.com/jjoshua2/open-problems/blob/63ebf104a5f10453bcd4049ee9f58455cd8adafe/research/FCC-analytic-Ewald-FD-schema-generic-qualified/RESULT.md) contains the public numerical sources/controls. Authorized private ZIP bytes, coordinates, wavefunction parameter payload, and raw receipt data remain privately retained, not published; this is a public derived diagnostic summary and receipt checker, not a self-contained public replay archive. All original raw and reviewed manifests are preserved in the private experiment evidence. No new ZIP read or target code run by the terminal reviewer.
