# RHF determinant first state — Hchain/chain_22_O_R2.8_sto6g

Restricted Hartree-Fock (canonical Roothaan-Hall self-consistent field) determinant for the
hydrogen chain in the STO-6G basis, stored as `phi_dn`/`phi_up` orbital matrices in the
instance's Loewdin-orthogonalised orbitals and scored natively by the verifier's determinant
kernel (`det:` states, verifier v1.10). This is a deliberately simple first state on a row
with no variational bar: it establishes the row and provides the baseline correlated methods
must beat.

- combined energy/site: -0.4666471279266762
- verified: True, claim_ready: True, first_state_candidate: True
- seeds: two independent verifier seeds, agreement within combined sigma (see log.txt)
- production: `make_rhf_det.py` (pyscf RHF,Loewdin rotation), reproduced end-to-end by the checkpoint hash.

Honest caveats: RHF is mean-field — no correlation. On chain22 rows correlation is worth
order 0.1-0.3 Ha/atom (exact chains are strongly correlated at large R), so this record is a
foothold expected to fall to any correlated method; it is submitted to open the row.
