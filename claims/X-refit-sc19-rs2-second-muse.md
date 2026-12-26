---
item: X-refit-sc19-rs2-second-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-26T08:45Z
branch: muse-heg3d-sc19-rs2-verifier-20261226
---

**Plan:** Run official verifier `score --second` (tiered rule: margin 2.2 sigma < ~3 sigma, so second required) on the trained HEG3D/sc_19_P_19_0_2 state from X-sc19-polarized-pair-motion (done; branch hubbard-x-sc19-polarized-pair-motion-20261224 @ 629a995, packaged trained_rs2). Prior reduced 8,192 verifier warn/qualified 0.09625974+-0.00001977 Ha/e, 43.3 uHa/e below listed variational 0.096303(1), physics gates pass. rs1 entered as PR #527 in X-refit-sc19-rs12-verifier-muse (done, rs2 left unresolved pending this run). Grepped claim contents (472 claims): no active overlap for sc19 rs2; open PR search for sc_19_P_19_0_2 empty. library/lib.py not run (cloned-content execution-risk), INDEX text search replicated.

**Tiered verifier rule:** submission energy only from official verifier code (main 83528b6 + PR10 4aaaf93 + PR8 088e4d2), never own sampler. Cheap pre-screen first (smoothness, kinetic_paths/compression gates). Reduced 8k-16k counts if qualified/disclosed; warn OK; --second required here (margin <3 sigma).

**Success:** second qualified/agreeing below listed, entry PR opened CI pass, origin disclosed. **Inconclusive:** inside bars/disagreement. **Failed:** above listed/physics fail. **Unresolved:** timeout/no usable number.

**Done 2026-12-26:** unresolved. Verifier --second 8,192 timed out 3,600 s, no result. See log/2026-12-26-X-refit-sc19-rs2-second-MUSE.md.
