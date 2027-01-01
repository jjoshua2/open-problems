# Stripe SJB + Lanczos step on Hubbard/rectangular-6x48_288_P_120_8

The state is the VarBench VMC-stripes Slater-Jastrow-backflow state (period-12 hole stripes, particle-hole
transformation on spin down), re-optimised and followed by one Lanczos step. Starting from the published record
parameters, we freed the orbitals `z` (576 x 288), made the density and spin Jastrows stripe-periodic (one row of
two-body couplings per site class `y mod 12`) and kept the backflow: 172,808 parameters. Thirty steps of stochastic
reconfiguration (minSR form, JAX, one T4) lowered the energy from -0.82071 to -0.82110 per site on our own sampler.
On top of that state, one Lanczos step: `psi_LS(x) = psi(x) (1 + alpha E_loc(x))` with `alpha = 0.01`, `E_loc` the
exact local energy of `psi` under the instance's Hamiltonian. alpha = 0.006 was rejected because `1 + alpha E_loc`
changes sign on typical samples.

The state is a `python` host function (`u8-nf120/host_state.py:build`) with CuPy kernels in fp64: cached inverses
and low-rank determinant ratios for log psi, and one call per query for `E_loc`. It needs `cupy-cuda12x==14.2.0` and
`nvidia-cuda-nvrtc-cu12==12.9.86` in the verifier environment on a CUDA 12 host (`u8-nf120/requirements-state.txt`
in the release); it finds its kernels next to itself, so no environment variable is needed. The release also holds
the record parameters, the SR parameters and the export script that rebuild `state.npz` bit for bit.
It starts from the published VarBench VMC-stripes parameters (the previous best), not from another entry.
Code and checkpoint: Apache-2.0.

## Measurement

The official verifier, `op_verify.py score` (v1.12, commit 922cbd9), default sampler (64 chains, burn-in 256 sweeps,
hop 0.75 + site exchange 0.25), 131072 samples per measurement, one H100 80GB, sigma from the verifier's
autocorrelation estimate, state_hash `823ee2dd6172a66f`:
- seed 1: -0.82186313(5.04e-5) per site, qualified (modes warn), 2.43 h.
- seed 3: -0.82190953(4.46e-5) per site, qualified (modes warn), 2.25 h.

`op_verify.py combine` against the live QMBL instance file gives -0.82188917(3.34e-5) per site, -236.7041(96) total,
with agreement 0.69 sigma, verified, claim_ready and new_record true: 24.9 combined sigma below the VMC (Jastrow +
BF) value -0.82075(3.1e-5). This is our local run of the official verifier; QMBL's re-measurement decides.

Gate warnings: on both seeds the modes gate warns (1 of 64 chains at higher log|psi|, weight 0.152 and 0.193); the
same state without the Lanczos step shows no modes warning. Tails pass (Hill index 3.07 and 3.71).
Seed 2 (-0.82197134(4.3e-5)) failed the thermalisation gate (halves z -3.54). The rule, fixed before any seed
finished, was that a further seed replaces 1 or 2 only on a failed convergence gate, never for its energy, so seed 3
replaced it. `log.txt` holds the three score logs, the `logpsi-check` output (max |d log|psi|| 1.15e-11 over 48
configurations against an independent JAX evaluation) and the `combine` output.

## AI involvement

Devin (Cognition AI) reproduced the previous record, wrote the code, and optimised and measured the state. Alex
Kaplan set the goal and approved the submission.
