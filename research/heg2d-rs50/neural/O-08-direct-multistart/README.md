# O-08: direct multi-start verification of the 26-electron rs 50 Coulomb 8 state

Direct all-electron Metropolis sampling of |psi|^2 of the frozen Coulomb 8 adapter
(`../HEG2D-laws/laws/coulomb4_8/`: `state.py` sha256 ed128f9a..., `scaled_310052.npz` sha256 a1d19b40...)
from three start families: uniform, triangular-lattice crystal, and compressed (uniform scaled by 0.25).
16 chains per start, 5 records per block, 2 sweeps per record, step 30.
Local energies use the verifier's continuum local energy (reverse-mode Hessian kinetic parts) on every second record.

To rerun the analysis, copy this folder next to `state.py` and `scaled_310052.npz` from `../HEG2D-laws/laws/coulomb4_8/`,
put the `data/pilot_*` folders in the working directory as `pilot_*`, and run:

    BURN_BLOCKS=1 python analyze_o08.py    # energy blocks 1 onward
    BURN_BLOCKS=2 python analyze_o08.py    # energy blocks 2 onward (records after 10 for structure)
    python energy_summary.py
    python struct_diag.py
    python kinetic_balance_o08.py          # <T_lap> - <T_grad> kinetic balance

`data/` holds the blocks sampled when the runs were stopped at 21:19 ET on 2026-12-23
(22 complete blocks per start; energy scored for blocks 0-9 of every start; `pilot_uniform/eblock_010_s2.npz` is partial and unused).
The final numbers are in `final_analysis_o08.txt`, `final_energy_summary_o08.txt` and `final_struct_diag_o08.txt`.
The report is `log/2026-12-23-O-08-Hubbard.md` on the `research-index` branch.
