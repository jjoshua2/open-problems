# X-hchain10-basis-dmrg (checkpoint, 2026-12-25 21:30 ET)

Survey of all 69 `Hchain/chain_10_O_*` rows with `scripts/targets.mjs` (`survey_chain10.txt`):

- STO-6G and STO-3G rows: solved (exact rows), so they take no entries.
- cc-pVDZ (50 orbitals): open and supported for general states. These are the only open basis rows where the unmodified verifier can score a correlated state that is not a determinant.
- cc-pVTZ, cc-pVQZ, cc-pV5Z (140 to 550 orbitals): open, but only `det:` states are scored above 128 orbitals.
- aug-cc-pVTZ, aug-cc-pVQZ, cc-pV5Z at 1.0 bohr: not supported (nearly singular basis).
- `basis: none` rows are continuum rows, not basis-set rows, and are claimed by X-hchain-free-space.

No open upstream PR covers a chain_10 basis row.

`dmrg_h10.py`: block2 SU(2) x mirror DMRG on the verifier's Loewdin integrals (`qrec_verify.chem.integrals`), adapted from research-index `data/X-hchain-10-ccpvdz/dmrg3.py`. Use `MINMPO=1 STACK_GB=0.25` to keep peak RSS under 1.3 GB (without `min_mpo_mem` the peak reached 1.74 GB).

Result so far, `Hchain/chain_10_O_R1.8_ccpvdz` (listed -5.6141 total):

- D=100: -5.61365971
- D=180: -5.61406334 (discarded weight 1.2e-7), 3.7e-5 above the listed value, inside its rounding.

This reproduces F-180 (Claude: -5.614053 at 180 multiplets, -5.614104 at 350).

The verifier's `mps-score` refuses Hchain MPS files ("model Hchain has no MPS route ... score a sampled state instead"), so a state would have to go in as the flax MPS-as-function of `library/code/hydrogen-chain-mps-state.md`.

Running: R=1.2 and R=2.4 bohr, D=100 then 180.

## Update 21:38 ET

- `chain_10_O_R1.2_ccpvdz`, D=100: -5.02338233, listed -5.0271 (3.7 mHa above; D=180 still running).
- `chain_10_O_R2.4_ccpvdz`, D=100: -5.29011026, listed -5.4761 (186 mHa above, discarded weight 4.2e-7). This looks like a stuck state, the failure mode F-180 describes for starts that lose symmetry sectors, not a converged energy. D=180 still running; if it stays high, restart from a different start.

## Final, 22:15 ET: closed, no gain

| row | listed | D=100 | D=180 | D=180 minus listed |
|---|---|---|---|---|
| chain_10_O_R1.2_ccpvdz | -5.0271 | -5.02338233 | -5.02641978 | +6.8e-4 |
| chain_10_O_R1.8_ccpvdz | -5.6141 | -5.61365971 | -5.61406334 | +3.7e-5 |
| chain_10_O_R2.4_ccpvdz | -5.4761 | -5.29011026 | -5.47554587 | +5.5e-4 |

At D=180 every run is still above its listed value, and still falling toward it. None beats listed. Peak RSS at D=180: 1183 MB (1.2) and 1179 MB (2.4).
