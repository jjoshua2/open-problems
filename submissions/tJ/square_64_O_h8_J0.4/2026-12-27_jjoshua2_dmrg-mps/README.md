# tJ/square_64_O_h8_J0.4 — SU(2) exact-MPS DMRG, Hilbert ordering

Exact matrix-product-state entry: SU(2)-symmetric DMRG (block2) at 1000 multiplets,
Clebsch-Gordan expanded to an Sz-resolved MPS of bond dimension chi_max 3292, written in the
qmbl-mps HDF5 format with its Hilbert-curve chain ordering in `site_order`.

## Method notes

- **Ordering is the lever on open squares.** At fixed multiplet count on this lattice, Hilbert-curve
  ordering converged 10-17 mHa/site below snake and diagonal orderings (measured at converged
  chi 300-780 during the campaign; the mechanism is boundary-condition dependent — periodic cells
  behave oppositely — documented in the research log). The interior entanglement profile of the
  converged state is nearly flat, so per-bond bond-dimension allocation has little to give here.
- **Convergence discipline.** Noise ramp with extended noisy sweeps then clean sweeps until the
  per-sweep drop fell below ~0.5 mHa/site at each bond dimension; warm-started chi 780 -> 1000.
  Final proper expectation (re-acted MPO, not the last DMRG eigenvalue) is the stated energy.
- **Verification economics.** The dense exact-contraction cost model gives 3657 Tflop for this
  file, over the verifier's default 2000 Tflop size gate. The tensors are CG-expanded and only
  ~2.7% nonzero; the symmetry-block contraction (verifier PR #14) measures the true cost as
  6.2 Tflop / 2.1 GB and completes the energy contraction in ~2 minutes on 2 cores. The research
  verification pair in `log.txt` was run with the block-aware path; see verifier issue #18 for the
  measured evidence that the dense gate excludes exactly the competitive exact-MPS entries.
  No lossy compression was applied to this state — compressing it to fit the dense gate would
  have discarded ~3.5e-3 of the weight and most of the margin below the listed best.

## State

- checkpoint: `tJ-square_64_O_h8_J0.4-su2-hilbert-D1000.h5` (417 MB gzip; 16.4 GB dense in memory)
- sha256: `027bbdf5d0665d149849a7c520d83a2447fbe01bfd516ed1d72e1b142eb6b80a`
- local basis `electron` (d=4), 64 sites, Hilbert-curve `site_order`
- production: block2 (SU(2) multiplet DMRG), export by CG expansion; code in
  https://github.com/jjoshua2/qmbl-artifacts/tree/main/lattice-dmrg

## Result

Energy per site: -0.6125058783 (deterministic exact contraction; see `log.txt`).
