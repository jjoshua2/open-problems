# Stronger 10×10 doped U4 finite Hubbard lower certificate: ext12

Same actual official instance and source as README_minimal.md, Nup=Ndown=40, 100 sites, periodic square torus, t=1 and U=4, raw unshifted Hamiltonian, no PH symmetry. Same exact finite root arithmetic; exact_finite.py unchanged from the minimal proof and original L10 checker. Numerical solver and moment enumeration source credited to detochenko (#346726), original full source archived separately at ../lts_hubbard_comp346726/run.py, SHA256 81c854a1a2b8366886e8fab9fdfb29741f6e51c2f0d99dc7654ac549b664ee12 (Apache-2.0). Original ext12 augmentation code from our prior archived extension.

The stronger relaxation adds the original farther-site density/hopping pairs with displacements 2≤x²+y²≤5 and all 12 ordered distinct nearest-neighbor pairs. It retains all minimal and global PQG blocks, raising local dimensions 14,14,4,4 to 74,74,32,32, 69170 local variables and 1357 equality rows. Warm initialization uses same-sector minimal solver state for global momentum primal and dual, zero local primal, and pads the old full local dual matrices to the new basis; asserts old operator lists are exact prefixes of enriched lists. The numerical initializer is not the certificate. Selected candidate has a fresh independent rational/radical verification of the larger relaxation with exactly the actual N=80 sector.

## Result

- Previous registry floor −1.338263/site.
- Verified minimal floor −1.183559/site, retained separately.
- New ext12 raw exact lower −344539143383862876262086670324163/297105609428491265975789813760000, outward safe −1159653/1000000/site, total −1159653/10000.
- +0.023906/site vs minimal, +0.178610 vs prior strongest registry floor. 79.15% of old gap closed relative to accepted variational estimate −1.11260534702/site. No claim this is a new variational record or exact ground state.

The 300-step numerical candidate −1.188660 was weaker than minimal and is preserved as a rejected intermediate. After 600 steps, proposal −1.15965160 passed independent exact verification (actual lower −1.1596520982778284, outward floor as above). Approximate model build 93.93s, solver ready 97.91s, total solve 244.27s, peak RSS 1,974,800KiB; exact checker 170.84s, max RSS 1,123,012KiB. Both exited zero under memory/time guards. Entire research lane including minimal took <10 min, one cloud CPU. This is a larger basis with a genuine strict additional certified gain, not transfer of a numerical score.

## Reproduce and verify

    cd lts_hubbard_L10_doped
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    # Rebuild prior minimal warm state if needed using README_minimal.md.
    python solve_ext12.py 4
    # Independent exact saved-state replay (only needs selected witness and exact checker + original base source):
    python exact_finite.py 10 4 40 ext12 ext12_U4_600.npz ext12_replay.json

The compact archive includes both minimal and ext12 source/log receipts, manifests, not the large witnesses (separate file hashes). Entire original minimal package kept immutable. No external submission.
