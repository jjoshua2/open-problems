# Hubbard exact-MPS methods experiment archive (2026-12-26)

Scripts and measurements behind the research-index entries:
research/hubbard-4x16-open-mps/README.md (case study, winnability, convergence economics)
and the exact-referenced ladder validation log entry of 2026-12-26.

- hubrun.py: SU(2) block2 DMRG driver for open Hubbard rectangles, arbitrary chain ordering
  (ysnake/chilbert/gilbert/hilbert). Validated against exact ED on 4x3 to 9 decimal places.
- hubexport.py: export block2 SU(2) checkpoints to the qmbl-mps format. Validated end-to-end
  at 3.6e-15 (verifier contraction vs block2 expectation on 4x3).
- speclong.py + ct3.py + escape.py: convergence-protocol tests on 3x4 n10 U8 (exact -0.668989859/site):
  long-schedule convergence, plateau-vs-floor diagnosis, noise-restart escape test.
- meas_small_ladder.py: verifier exact contraction (energy + variance) of converged ladder states.
  small_ladder_meas.json: the measured ladder — gaps 1.3313/0.3451/0.1200/0.00197, variances
  4.029/2.192/1.037/0.0290 at SU2 chi 8/16/32/128, pairwise exponent converging to 1.148.
- overlap_ladder.py: eigenbasis-overlap spectrum measurement. NEGATIVE RESULT: blocked by
  fermion sign-convention mismatch between block2 QC exports and NetKet eigenvectors
  (amplitude magnitudes match exactly, signs uncorrelated — the conversion is pure-sign
  but not a simple crossing parity; unsolved).

Additional archived items (evening):
- overnight.sh + snapwatch.sh: automated production ladder pipeline (snapshot at stage
  transitions, export, exact variance measurement, serial on cores 8-11)
- varnative2.py: multiply-fitting variance measurement — NEGATIVE result (tail-blind, 4.6x low)
- spin_su2c.py: spin driver patched with compressed-Hilbert ordering for non-power-of-2 lattices
