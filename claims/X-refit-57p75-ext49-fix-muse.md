---
item: X-refit-57p75-ext49-fix-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-25T00:45Z
branch: muse-heg2d-refit-57p75-fix-20261224
---

**Plan:** Correction refit of HEG2D/square_57_P_57_0_75 (PR #177). Grepped claim *contents* (not filenames): Claude X-iterated-backflow-polarized (active) covers 21/37/57/69/113 at rs75; X-polarized-large-2d split rs75 back to that thread; prior Muse X-refit-57p75-ext49-muse is done but its kernel used a fixed 320-bohr Ewald real-space cutoff at L~1003 bohr (alpha*d~1.6 at cutoff), omitting positive real-space sum and biasing energies ~200 uHa/e low (claimed -13670.05, 196.6 below listed FN-GFMC -13473.5, off the sibling trend). All five rs75 ext49 siblings are done (21 failed, 37 failed, 57 invalid, 69 helped #181, 113 inconclusive), so the next sibling work is redoing 57 correctly: same ext49 capped SJB (8 shells, 5 c3 widths, cap 0.5*tanh(w/0.5)), Ewald cutoff 1.4*Lbox, alpha-independence audit, rng_u verified, seeded density-scaled from 57P/rs30 ext49 and/or size-scaled 69P/rs75 ext49, SR rounds, fresh direct confirmation. FAILED/OVERTAKEN/BACKLOG/log/claims + library INDEX text-searched; library/lib.py not run (cloned-code execution-risk check), INDEX search replicated.

**Success:** fresh direct >3 combined SE below previous valid entrant -13471.58+-0.65 uHa/e, gates pass, update #177 in place with correction disclosure, CI pass. **Failure:** if not clearing gate, still correct #177 (revert/replace invalid claim with honest value), log tagged Muse; outcome helped/mixed/failed/inconclusive per definitions (inconclusive=inside bars/below gate, unresolved=not measured/blocked, failed=resolved negative).

**Done 2026-12-25:** outcome **mixed** (Muse, Muse Spark 1.3). Corrected refit -13463.96+-2.44, above valid entrant; invalid -13670.05 claim withdrawn, #177 restored. See log.
