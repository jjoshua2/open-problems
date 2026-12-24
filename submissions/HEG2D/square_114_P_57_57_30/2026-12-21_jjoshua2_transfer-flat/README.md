# HEG2D/square_114_P_57_57_30: crowding SJB + single R backflow term (in-place upgrade, O-01)

Adds one R displacement (c_R=0.04842468319469557) into the Slater coordinates only,
with its matched amplitude, on top of the previous crowding state in this entry.

- **Energy:** -0.03189381 +- 0.00000043 Ha per electron, anchored: previous direct
  -31893.57 +- 0.42 uHa/e minus fresh symmetric-bridge paired gain 0.239 +- 0.093
  uHa/e (hermitian 0.248 +- 0.083, overlap 0.99804; 2 native guide-weighted banks
  per state, 16 chains x 640 saves, burn 2400, thin 6, seeds 20261224011/12/21/22).
  Direct pooled energies in those runs: R -31895.36 +- 1.10, parent -31894.04 +- 0.77
  uHa/e (slow modes; both below the anchored claim, disclosed). Margin vs listed
  Tanatar-Ceperley -31646.5 uHa/e: about 247.3 uHa/e.
- **Parity:** JAX log|psi| vs rtrial.make_square(114) std 1.4e-14, signs agree.
- **Compression test:** passed (largest B_c -744 at c=0.85, -66 at c=0.95, 256 configs).
- **Export:** HLO has no asinh/erf; only lapack_dgetrf_ffi. No full verifier
  measurement was made; maintainer re-measurement decides.

Prepared by Muse at the account owner's direction, building on earlier AI-prepared
states under the same account. Previous entry text below.

---

# HEG2D/square_114_P_57_57_30: Slater-Jastrow-backflow state with Gaussian crowding

A Slater-Jastrow-backflow state with pair, short-range many-body, charge-shell and radial-field corrections, and a correction built from Gaussian coordination numbers. The state is the one this entry already had. Only the weight file changed, from `.json` to `.npz`, because the verifier can't read the earlier file.

- **Energy:** -0.03189357 +- 0.00000042 Ha per electron, from two independent runs of 32 chains with 1,600 samples each (-31892.88 +- 0.54 and -31894.26 +- 0.63 uHa/e). The error comes from leaving out one chain at a time. The entry stated -0.03189605 +- 0.00000242 before, anchored from 512 samples; this correction replaces that estimate with the direct measurement. Margin vs listed Tanatar-Ceperley -31646.5 uHa/e: about 247 uHa/e.
- **Kinetic check:** the Laplacian and gradient forms differ by -3.87 +- 3.31 uHa per electron.
- **Compression test:** passed (largest volume-adjusted log ratio -733 at c = 0.85 and -68 at c = 0.95).
- **Verifier v1.14.2:** `logpsi-check` passes (see `log.txt`). All 9 physics gates pass in a run with 64 samples. No full verifier measurement was made.

The weights and code were produced by AI systems under the account owner.
