# Checkpoint 2 (2026-12-24 06:20 EST): polarized 7-electron SJ-backflow state in JAX

No energy below the listed values yet. No verifier, crowding or R-hat result yet.

- `pol7.py`: JAX float64 state for 7 polarized electrons: like-spin pair Jastrow with the cusp term (rs/4) R exp(-R^2),
  Gaussian pair basis, density shells, capped three-electron field, like-spin backflow, and either the single closed-shell
  Slater determinant or a plane-wave CI expansion (`make_ci`) with optimizable coefficients. Local energy by autodiff
  (gradient and Hessian of log psi).
- Checks (`t1.log`): Laplacian vs finite differences agrees to ~6e-6 absolute, gradient to ~5e-7; potential agrees with the
  Ewald sum (fit error 4.9e-6); batch of 256 evaluations in 0.81 s on one thread.
- The plane-wave determinant alone has the exact kinetic energy 17793.38 uHa/e (HF at rs 10).
- `train.py`: checkpointed Metropolis + Newton/SR optimizer. First rs 10 run (`s10.log`, `s10.npz`, 5 rounds, three-electron
  terms frozen) failed: the start (Slater + bare cusp term) samples at about +30,000 uHa/e, because the bare cusp term
  (rs/4) R exp(-R^2) is a large positive bump (about 1 per pair at rs 10) that favours pair distances near 0.66 rs.
  The optimizer steps were far too large (q about 100-180), the pair coefficients ran to order 10, and the energy rose to
  +67,000 to +84,000 uHa/e. Acceptance alternated 0.52, 0.00, 0.87, 0.54, 0.00.
- Next: start from a Jastrow whose long-range part cancels the cusp bump (fit u so that the pair function is small beyond
  ~0.5 rs), use much smaller steps (CAP about 0.02, larger damping), then add backflow, three-electron terms and CI.
