# Checkpoint 4 (2026-12-24 07:45 EST, Hubbard): exact verifier Ewald, standardized SR, symmetry-tied CI shells

Energies in microhartree per electron. Listed sc_7_P_7_0 (untried.csv, Ha/e): rs 1 1.1203575(3.5), rs 2 0.110850(1), rs 5 -0.0664225(0.5), rs 10 -0.0531436(0.25).

## Done
- `pol7c.py`: potential replaced by the exact periodic Ewald sum of verifier v1.14.3 (same kappa = 6/(1.5 L), 125 images, 967 half reciprocal vectors, same constants; tables rebuilt in units of rs). Max pointwise difference to the verifier Ewald: rs 1 2.5e-10, rs 2 6.3e-11, rs 5 3.8e-10, rs 10 2.3e-10 uHa/e (`pot_check.py`, `pot_check.log`).
- `pol7c.py`: three-electron field capped per electron by 2 tanh(w_i/2) (F-152); optional symmetry-tied CI: `cs` = one weight per cubic shell multiplying the fixed CI coefficients.
- `shells.py`: groups expanded CI determinants into exact cubic orbits. ci/ci_rs{1,2,5,10}.npz hold about 12 shells each: rs 10 202 dets / 12 shells, rs 5 208 / 12, rs 2 244 / 12, rs 1 244 / 12. The first 112 dets at rs 10 form 7 shells. rs 10 determinants and signs match checkpoint-3 cij112 (ratio constant 0.9905 from normalization).
- `train3.py`: standardized SR (columns of O divided by std(O_k); dead columns with std ~0 get no move), CAP 0.01, damp 0.05, per-parameter move limit PMAX 0.05, re-equilibration after every update (adaptive step to acceptance 0.45-0.55, then 20 sweeps), chunked evaluation.

## rs 10 joint runs from checkpoint-3 cij112 (K=112 CI x Jastrow x backflow), training-batch energies
- t10_112 (3-body free, no PMAX): rounds -52,607 +- 124, -52,532 +- 113, then -16,113 +- 2,062 (sd 46,072): diverged; f0 drifted to -11.
- t10_112b (3-body frozen, PMAX 0.05) and t10_112c: identical, rounds -52,607, -52,264, -52,122, -52,392, -52,559, -52,414 (se about 115-216). No improvement over the start; the CI shell weights cs stayed within 0.2% of 1.
- Diagnosis (dbg_sr.py): the correlation matrix of the standardized O columns has eigenvalues from 1e-11 to 12 (near-linear dependence among Jastrow/shell/backflow columns), so the SR solve gives huge raw steps (q about 4, raw parameter moves of order 10-100) and progress needs the step caps; the capped steps did not lower the energy. fv, ft have zero derivative at zero (quadratic terms), so they never leave 0 without a nonzero start. fs duplicates the shell parameters p.

## Not done
No fresh independent VMC of a new state, no crowding check, no packaged verifier state, no logpsi-check, no verifier score. rs 5, 2, 1 not run (CI shell files prepared).
Next: eigenvalue truncation of the SR matrix (drop directions below ~1e-3 of the largest eigenvalue) with a line search on the training batch, start fv/ft at small nonzero values, then independent VMC.
