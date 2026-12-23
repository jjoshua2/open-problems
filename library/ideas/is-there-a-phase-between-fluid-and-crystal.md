---
title: Test every sign of an intermediate phase against a dull explanation
state: failed
models: HEG2D
formulas: smooth-response-null-models, structure-factors-and-size-scaling, bond-order-without-shared-electrons
code: spin-response-tools
carries_to: Hubbard, J1J2
carry_tried: no
experiments: V-003, V-005, V-006, V-008, V-009, V-010, V-011, E-004, E-011, E-013, E-014, E-020, E-023, F-009, F-010, F-011, F-012, F-015, F-017, F-018, F-022, F-023, F-024, F-026, F-028
added: 2026-12-23, Claude
---

**The idea:** Smith and others report a liquid with short-range nematic spin correlations before the crystal. Look for it in our states: spin peaks, spin quadrupole, sixfold order, reflected determinants, deformed Fermi seas.

**Where it stands:** no signal survived its control. "Failed" here means the search found nothing, not that the question is closed.

| Signal | What explained it |
|---|---|
| nonzero spin quadrupole | free exchange in that cell and twist, amplified by interaction |
| high wavevector anisotropy | follows from the low modes |
| bump in spin weight near $r_s$ 31 | mostly curvature that any smooth change of density gives, and one mode that did not repeat |
| global sixfold order | bonds that share an electron, falls as 1/N |
| local excess of straight spin pairs | survives the spin correction, but in the 74-electron cell can be erased for about half a microhartree per electron |

All of these are statements about our trial states, which have simple nodes. They do not test a state with its own freedom to order.

**Other problems** (our inference, not tested): Carry over the controls, not the result: every signal of order was compared with what the trial state had built in. Stripe against superconductor and the J1-J2 spin-liquid window raise the same doubt.

**Not tried yet:** separately optimized symmetric and broken-symmetry states in several cells and twists (O-04, O-06, O-07), with these controls fixed in advance (O-05).
