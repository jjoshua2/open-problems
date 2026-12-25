# Stripe Slater-Jastrow-backflow, minSR-refined (6x48, U=8, Nf=126)

**Result.** -0.7491025(380) per site (-215.7415 ± 0.0109 total), from two independent first-sampler
`op_verify.py score` runs combined with `op_verify.py combine`. The standing VMC record is
-0.7483403(313) (-215.522 ± 0.009), so the gap is 7.6e-4 per site, about 15.5 combined sigma. The
FN-GFMC projected estimates on the instance at measurement time (-217.146 and -215.991 total) both lie below
this energy, so `below_estimates` is empty and `claim_ready` is true with two first-sampler runs.

**State.** The starting point is the published VarBench VMC-stripes state for this instance: a
particle-hole Slater determinant with Jastrow and backflow. We reproduced it from first principles
(Fortran VMC gives -0.748350(40), against the published -0.748340(31)), then optimised with minSR on one
T4 for 777 steps:
- free orbital coefficients `z`;
- density and spin Jastrows `w`, `u`, reduced to period-16 stripe classes (translation-invariant
  along the 6-axis, period 16 along the 48-axis);
- backflow `back`, then site-dependent backflow `back_site` and `b4_site` with the same period-16 classes.

`state/host_state.py:build` evaluates log psi in a CUDA kernel, using cached determinant updates
(`gpu_kernels/hubkern`). Code, checkpoint, score cards and logs:
[alkaplan/qmbl-hubbard-6x48 u8-nf126 @ 2663f45](https://github.com/alkaplan/qmbl-hubbard-6x48/tree/2663f45591b3382b6bfe75ab55b73134f4221d48/u8-nf126).

**Measurement.** Verifier commit 922cbd9e751712b2247d7328967ea5c1f32ec582, unmodified. The instance
file is the live qmbl.org JSON, sha256 409297f8...4918f3. Each run used 1x H100, Python 3.13,
JAX 0.8.3, NetKet 3.22.4 and CuPy 14.2.0:

    XLA_PYTHON_CLIENT_PREALLOCATE=false QMBL_HUBKERN=QMBL_HUBBARD=<repo>/gpu_kernels \
    python op_verify.py score --instance-file instance.json --state python:<repo>/state/host_state.py:build \
      --params <repo>/state/run10_full.npz --seed {1,3} --max-hours 4 --out score_s{1,3}.json
    python op_verify.py combine --instance-file instance.json score_s1.json score_s3.json --out combine.json

| seed | E_total | sigma | E/site | status | Geweke / halves | R-hat max | ESS bulk | Hill |
|---|---|---|---|---|---|---|---|---|
| 1 | -215.7435 | 0.0144 | -0.7491094 | warn (modes) | +2.18 / -0.42 | 1.0054 | 78.7k | 3.07 |
| 3 | -215.7387 | 0.0169 | -0.7490929 | warn (modes) | -0.60 / +0.28 | 1.0042 | 79.2k | 3.30 |

The two seeds agree to 0.22 sigma. On both runs, the modes gate warns because one of 64 chains sits
about 1.1 above the median log|psi|, with weight 0.12 to 0.14. Every other gate passes.
`logpsi-check` on the 96 configurations in `state/logpsi_configs.npz` (64 equilibrated, 32 random; log psi
from scratch) gives max |d log|psi|| = 0 and max |d phase| = 0, so it passes; the output is in
`logpsi_check.txt`. An earlier check on an H100 with another 96 configurations gave 5.7e-14 and 0. The measurement logs are in `log.txt`.
