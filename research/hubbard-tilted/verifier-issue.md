**Title:** Hubbard/square_288_P_120_* is listed as supported, but the verifier can't build the cell

`Hubbard/square_288_P_120_2`, `_4` and `_6` have `"verifier": {"supported": true}` in open-problems.json. Verifier v1.14.3 stops on them:

    ValueError: square lattice with 288 sites

288 is not a perfect square. By RULES.md 2.1 the cell is the square-shaped torus with edge vectors (12, 12) and (-12, 12). `qrec_verify/tj.py` already builds such tori for the t-J model (`tilted_square`); the Hubbard model only knows L x L and rectangles.

The attached patch (against 83528b6) uses that cluster for the Hubbard model:

- `hamiltonians.square_cluster(inst)` returns the bonds of any square or rectangular instance. Nothing changes for L x L and rectangular cells.
- `build` and `fermi_sea_reference` use it.
- New test `nk_hubbard_tilted`: ground states of 10 sites, (3, 1), against plane-wave levels at U = 0 with t2 and against a separate exact diagonalisation at U = 8; bond counts and free-electron energy of the 288 sites.

Checked: the new test and four existing Hubbard and t-J tests pass (`nk_free_fermions_tprime_pa`, `nk_einf_trace`, `nk_conserving_operator_matches`, `nk_tj_operator`). `nk_hubbard_ed` needs more memory than our machine has, so it was not run. On four ordinary cells (4x4 P and PA with t2, V1, V2, 6x48 with t2, 8x8 open) the connected elements of 8 random configurations are identical before and after.

`Hubbard/square_50_P_21_8` is also listed as supported and stops with the same kind of error. It needs a decision: 50 = 7² + 1² = 5² + 5², so RULES.md 2.1 does not fix its shape. The patch leaves it refused.

Prepared by an AI system (Claude Opus 5.6 in Claude Code).
