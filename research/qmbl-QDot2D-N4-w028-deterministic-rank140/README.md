# QDot2D four electrons, ω = 0.28: determinant-free exact finite-subspace variational evaluation

**Instance:** `QDot2D/harmonic_4_O_3_1_w0.28`. Fixed N_up=3, N_dn=1, strictly two-dimensional harmonic trap, ω=7/25, ħ=m*=e²/ε=1, no field. Total effective Hartree (not per electron). The Hamiltonian is Σ_i(−Δ_i/2+ω²|r_i|²/2)+Σ_i<j 1/|r_i−r_j|. QMBL source [literal instance](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/blob/8f93cdc52874c5da118c520485f6ce9b5d2eda16/data/QDot2D/harmonic_4_O_3_1_w0.28.json), identical live blob d48f26710805c00d7bc0c21ed1c2e00cc5f6b262.

**Deterministic restricted lowest eigenvalue:** [3.714488555990679, 3.714488556990680] effective Ha. Both endpoints round to **3.71448856** at eight decimal places; no statistical sigma. The explicit witness Rayleigh interval is [3.714488556990679,3.714488556990680]. The lower endpoint is ONLY a bound on the minimum in the stated rank-140 subspace; this is not an exact full-Hilbert ground state or a global ground lower bound.

The fixed F_A,P basis is 128 type0 and 12 type2 rotational scalar signed-polynomial, symmetrized Gaussian vectors, defined in `basis.json`. In dimensionless Jacobi vectors X=√ω(r1−r2), Y=√ω((r1+r2)/2−r3), Z=√ω((r1+r2+r3)/3−r4), the polynomials are P=X×Y and Q=(3|X|²−4|Y|²)(X×Z)−8(X·Y)(Y×Z). Gaussian orbit uses rational Jacobi permutation T on three up electrons; code integer t=4T, B=tᵀAt, so exponent −Σ_cart JᵀBJ/19200 equivalently −Σ_cart JᵀTᵀATJ/1200. The identity gives B=16A. These sign-representation orbit polynomials enforce all like-spin antisymmetry in the fixed spin component (and full antisymmetry by spin-component extension); L=0; S purity is not asserted. Published corrected N=4 ground reference is L=0,S=1 (Pederiva, Umrigar, Lipparini, [erratum](https://arxiv.org/abs/cond-mat/0305710), PhysRevB68.089901); this is the reported sector, not an independent proof that our finite span contains the full actual ground. Exact COM oscillator factor contributes +ω. Full Coulomb/trap/kinetic form, all coordinate tails retained analytically. No fixed-node projection, finite spatial domain cutoff, or softened interaction.

## Rerun

From this directory with Node.js CommonJS:

```sh
node verify.js basis.json
````

The self-contained verifier uses only built-in JavaScript BigInt arithmetic, no dependencies, network, reference-energy input or stochastic sampler. It derives the interval from the basis, integer witness q, fully directed analytic integrals and strictly positive Gram and shifted-Hamiltonian pivots, then prints JSON with `energy:"3.71448856"` and `sigma:null` (the energy is derived, not a hardcoded target). To independently repeat using another exact Coulomb moment quadrature and elimination order:

```sh
node audit/independent/alternate.js basis.json
```

The archived independent receipt rechecked all 9,870 triangular matrix elements, 43,161 primitive visits, three total moments, and 280 strictly positive Gram/shifted-H pivots. 140 Gram and 140 shifted H−LS pivots prove subspace and restricted lower; q is the upper witness. See [author mathematical detail](audit/author-note.md), [independent report](audit/independent/README.md), [author output](audit/receipt.json), and [independent output](audit/independent/alternate-receipt.json). Receipts and official source JSON are provenance/audit files, not input to verify.js. Actual calculation needs no fitted checkpoint other than the literal basis and witness; no sampling error bar. All code and original basis and receipts provided for rerun/copy under Apache-2.0.

## Comparison and scope

Official best listed variational VMC 3.7194±0.0001 effective Ha. Certified feasible U is 0.004911443009320 Ha below its printed center. Projected FN-DMC 3.7145±0.0001 is a separate class and consistent in its uncertainty; no projected record claim. This is a deterministic finite-subspace result as described in [QMBL RULES §8.3](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/blob/main/RULES.md#83-unpublished-results) and requires maintainer verification under §8.4. Not yet an accepted or measured leaderboard entry.
