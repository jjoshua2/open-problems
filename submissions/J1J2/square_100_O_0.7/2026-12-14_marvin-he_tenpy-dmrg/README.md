# Two-site DMRG (TeNPy) on J1J2/square_100_O_0.7

A matrix product state with bond dimension 2048 along a snake through the lattice, from two-site DMRG with TeNPy 1.1.1. The total Sz is conserved. The bond dimension was raised step by step (256, 512, 1024, 1536, 2048) and each step starts from the state of the step before. From bond dimension 1536 on the DMRG environments were kept on disk.

The file is dense as MPS_FORMAT.md asks and uses HDF5's gzip filter, so h5py reads it as usual. MIT licence for the code and CC BY 4.0 for the state.

## Measurement

The energy is the exact contraction of the state with the Hamiltonian, so it has no error bar. The verifier (382be16) gets -0.474628427 for this file. It skips the sampling check, because the check needs more memory than the verifier's limit of 8 GB. The DMRG log and the verifier's scorecard are in log.txt.

## AI involvement

Claude Opus 5.5 in Claude Code wrote the code and ran DMRG and the verifier. I set the goal and the first targets and decided what to submit.
