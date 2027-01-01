QMBL lists 80 `Holstein`, `HubbardHolstein` and `BoseHubbard` instances that the verifier refuses. This makes it measure them. Prepared by an AI system for jjoshua2.

**What it adds**

- `qrec_verify/bosons.py` (355 lines): the operator, the two samplers, a lower-bound gate (`floor`) and a known state. About 40 lines elsewhere connect it to `info`, `neel-check`, `score`, `score --second` and `combine`.
- A state is log psi of occupation numbers: electrons first, then the phonons on each site, or the bosons on each site. The state formats are the existing ones.
- A score counts at most 127 bosons on a site, with psi = 0 above that in the sampler and in the local energy. So it measures an upper bound for any state, and a state has to declare no cutoff.

**How it was tested**

- `tests/test_bosons.py` (226 lines, 45 tests, about 5 minutes on a CPU) compares every matrix element, and the energies of both samplers, with an exact diagonalisation from Kronecker products on nine small systems. It also reaches two energies listed on QMBL, to 0.0001 and 0.002. One state is built to look lower than the ground state through the cutoff, and the verifier is not fooled.
- The known state is exact on all 80 instances.
- `Holstein/chain_30_P_f1_w0.5_g1.40712`, a full pair: -0.141223(10) and -0.141214(13) per site. The state's closed-form energy is -0.141213.
- `BoseHubbard/square_64_P_b64_U16.8`, a full pair: -0.52263(33) and -0.52311(32) per site.
- Your existing tests pass with the versions in `requirements.txt`. Julia, ITensor and the `--big` checks were not run. `nk_chem_large` needs more than 16 GB, so it ran with 128 configurations at a time, a shorter burn-in and half the samples.

**Limits**

- No GPU run, so the speed on your hardware is unknown.
- No MPS files, no `ed-gate` and no phonons on lattices other than chains. Bose-Hubbard lattices above 31 bosons a site on average are refused.
- Weight that no chain reaches stays unseen, as for the fermion models.
- The instance files are not included, and the version number is left to you.

Other kinds can follow the same way, one pull request each: atoms and molecules, hydrogen solids, larger hydrogen chains, spin chains. This table lists all 693 rows without a verifier and what exists for each: https://github.com/jjoshua2/open-problems/tree/research-index/audit/verifier-coverage