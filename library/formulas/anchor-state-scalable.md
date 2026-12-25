---
title: Anchor state for the 2D gas that needs no fit at each size
origin: ours
source:
models: HEG2D
status: derived
checked_how: Muse 2026-12-24: cost of the determinant measured up to 384 electrons; the energy was not compared
code: 
experiments: O-12, E-356
carries_to:
carry_tried: no
added: 2026-12-24, Muse
---

Plane-wave closed-shell determinant + density outer p=1+rs/20, tau=18.9698943(rs/50)^1.5, ell=4sqrt(tau), L=rs sqrt(pi N): analytic in N,rs,twist, no fitted checkpoint. Determinant is cost bottleneck (measured slogdet exponent 2.54, N=26-384, contended; rank-1 updates + periodic refactorisation scalable route); density/map FFT modes G=4N/pi at qcut=2/rs. Energy vs fitted: unresolved (Muse), locked test 26e rs30 within 150 uHa/e of fitted SJB, kill >300. Log: log/2026-12-24-O-12-MUSE.md. INDEX regeneration owed (lib.py not run, execution-risk).
