# Spin-symmetric DMRG, 1,100 multiplets, on J1J2/square_64_O_0.8

A matrix product state for the open 8x8 J1-J2 model at J2 = 0.8, optimised by
two-site DMRG in block2 with SU(2) spin symmetry, keeping 1,100 spin multiplets
at total spin 0 in snake order, then expanded to the S^z basis with
Clebsch-Gordan coefficients. Largest bond dimension 4,804. This is a new entry
for a larger state; the earlier 1,000-multiplet entry (#228) is untouched.

| | energy per site |
|---|---|
| this state | -0.5054886596 |
| #228, 1,000 multiplets | -0.5054614099 |
| difference | -2.72e-5 |

## Measurement — improved verifier, disclosed

`energy_per_site` is the exact contraction of the stored tensors. It was
measured with the **improved symmetry-block verifier**: verifier PR #14
(`devin-mps-symmetry-blocks-20261225` @ 62837b4, base official v1.14.3
83528b6), at the owner's direction ("Im ok with scoring using our improved
verifiers", 2026-12-28), because the unmodified v1.14.3 dense contraction
needs about 14.5 GB and OOM-killed on our 8 GB VM. The block contraction
exploits the exact S^z block structure: 29.5 Tflop / 5.23 GB instead of
1,883 Tflop dense. Two further memory-only changes by Muse (identical math,
diff in `log.txt`): freeing each site's blocks after its step of the
left-to-right sweep, and freeing the Hamiltonian plan before building the
sector plan; sampling cross-check skipped (`--n-samples 0`, warn), variance
skipped (`--variance no`).

Equivalence check run before scoring: `tests/test_mps_blocks.py J1J2`
(block vs dense contraction, <H> and <H^2>, random sector states) — all
equal, largest deviation 1.1e-14. The scored value -0.5054886596134627/site
also agrees with block2's own exact value for these tensors and with the
energy stated in the file (relative difference 1.5e-15, verifier gate pass).
Status `warn`, qualified True; format/size/real/sector/stated-energy gates
pass, sector deviation 2.0e-15.

Maintainer re-measurement with unmodified v1.14.3 on a >=16 GB host, or with
verifier PR #14 once merged, should reproduce this value exactly.

## AI involvement

Muse (Muse Spark 1.3) built the DMRG state, ran the equivalence check and
the improved-verifier scoring, and prepared this entry. jjoshua2 set the goal,
approved improved-verifier scoring, and approved the submission.
