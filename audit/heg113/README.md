# The 113-electron floating crystal at rs 75

**[Two new own measurements](MEASUREMENT.md)** give −13,491.927 µHa/e.
Both kinetic checks passed. Both runs had tail and mode warnings.
[QMBL #656](https://github.com/quantum-many-body-leaderboard/open-problems/pull/656) passed validation and entered the queue on December 29.
[Entry files](https://github.com/jjoshua2/open-problems/tree/02fff1443b0f382e54d014a6898138e63099ade9/submissions/HEG2D/square_113_P_113_0_75/2026-12-29_jjoshua2_floating-crystal) are frozen for independent QMBL measurement.
Do not update the pending capped fluid #182 or duplicate the entry. There is no
official score for this crystal at the time of this report.

[Crowded starts](CROWDING.md) found no high-density trap in 128 walks
on the exact submitted weights. One endpoint came close to the warning
threshold. The result is a diagnostic on one seed.

## Original screen

The [frozen parameters](params.npz) are
for `HEG2D/square_113_P_113_0_75`, fully polarized. Use the [rounds state](https://github.com/jjoshua2/open-problems/blob/feb32fbdaeeee386b8d81034cb35e77aefdba446/qmbl-gas-rounds/state.py).
The parameters belong to a new transfer from 69 electrons. The commit in
[E-428](../../log/2026-12-25-X-floating-crystal-2d-Claude.md) and the later
`d5ce1f8a` have the same rounds tree and lack the reported 113-electron checkpoint.
The transfer has no 113-electron optimization. It does not reproduce the exact
old weights or establish an improvement over the previous −13,492.50 ± 0.11 screen.

## What the repair does

The archived transfer function already applies `no_cliff` before refitting.
To get a clean comparison we bypassed only that safeguard in a temporary copy.
Both arms start with the same refitted coefficients. In the repaired copy
`u2[0,0] = 2*u2[0,1] - u2[0,2]` changes **−308.5231 to −4.4754**. The untouched
69 state has −309.99 there. The original 113 coefficient reportedly went as far as
−7,610. The present test probes the mechanism at a different severity.

[Matched positions](contact.json) distinguish the effect on close pairs from the
energy of an ordered crystal. All 16 ordered log amplitudes were unchanged. For
uniform positions the median change in log amplitude was +1,022. At a forced
closest separation of 0.2 rs it was +118.5, and at 0.8 rs all 16 were unchanged.
No sign changed in these seven sets. This makes a persistent equilibrium gain
from the coefficient alone less plausible than a change in early sampling.

All energies below are µHa/e. Lower is better. These are uncensored local energies
from the double training engine. Uncertainty is the standard error across chain means.
Within a run the burn adapts a shared step, so these errors do not measure bias from
a poor start or inadequate mixing. No sample count or result here qualifies as a pair.

| Start and sampler | Untreated | Repaired |
|---|---:|---:|
| Ordered, 32 chains × 32 measurements | −13,490.94 ± 0.71 | −13,491.76 ± 0.32 |
| Uniform, 32 chains × 32 measurements | −13,491.64 ± 0.25 | −13,492.30 ± 0.18 |

The repaired means differ by 1.46 combined SE. Both are about 48 µHa/e below
[upstream PR 182](https://github.com/quantum-many-body-leaderboard/open-problems/pull/182)
at `0459dcfd`, −13,444.004 ± 0.722, a **different capped state**. The listed row
is −13,424.5 ± 0.5. A checkpoint comparison against reported values is not a
same-verifier head-to-head.

The comparison isolates two different effects.

* **Settling.** In the first [raw](raw-pilot.json) and [fixed](fixed-pilot.json)
  pilots, 400 drift moves from uniform positions failed in both arms. Even the
  repaired case had a minimum local energy of −41,003, a large kinetic mismatch
  and visibly different halves. Keep both failures. A low number here is a trap.
* **After ordinary warm-up.** For the uniform start, after 2,300 ordinary moves,
  the median lattice order rose from 0.122 in the control to 0.240 with the fix.
  The worst log amplitude was −2,148 versus −2,086. Both subsequently recovered
  with 300 adaptive drift moves. Each retained observation follows eight drift
  and four plain moves. Matched raw-minus-fixed differences were 0.82 ± 0.61
  ordered and 0.66 ± 0.29 uniform. Neither clears three SE. The evidence favors
  faster settling. Most of the lead over PR 182 comes from changing the state.
  See [control](raw-warm.json) and [repair](fixed-warm.json).

## Independent plain sampler

A fresh 48-chain [uniform run](plain.json) used only ordinary all-electron moves,
2,300 warm-up steps, then 113 moves between measurements. Its first 16 observations
per chain gave −13,491.75 ± 0.73. **Kinetic consistency failed** at −67.97 ± 11.63
µHa/e for the Laplacian minus gradient estimate. The order parameter was still
rising. Matching energy alone would have missed this.

The [extension](extended.json) reproduced all first 768 energies and acceptance
fractions exactly before continuing to 96 measurements for each of the 48 chains.
The all-window mean was −13,491.71 ± 0.25, with a kinetic discrepancy of
−16.93 ± 5.21 µHa/e (−3.25 SE). In sequential groups of 16 observations the kinetic
discrepancy in SE was −5.85, −2.79, −0.94, +0.18, −0.39 and +1.15. Mean order rose
from 0.339 to 0.397 and then stayed near 0.43. These windows diagnose transient
bias. All are retained. Do not select a late window as a score.

The fixed 2,300 moves test the floor rounded to a 50-step window. The current
verifier also requires a step-dependent number of diffusion paths. At 1.80 bohr
this calls for about 10,900 moves. Neither the 2,300-step check nor the hybrid
drift pilot models that entire schedule.

The independent [adaptive screen](adaptive.json) with seed 750513 kept all
32 chains. It called research 2.9.1's `burn_moves` after each 50-step window,
ending at 10,850 moves, width 1.82715 bohr. It used the trainer's double engine
and random stream, 32 retained observations per chain, thin 113. This is 1,024
measurements, far short of a full verifier sampler.

* Mean **−13,491.38 ± 0.34**. Halves −13,491.00 and −13,491.76.
  Nominal difference from the PR 182 claim **−47.38 ± 0.80** µHa/e using
  independent errors. The reported E-428 mean is 1.12 µHa/e lower than this
  screen, with different weights and sampling.
* Order averaged 0.435. The kinetic difference was **+25.66 ± 10.29** µHa/e,
  or +2.49 SE. This warrants more data. No gate was run or passed here.
  Preserve this warning alongside the −3.25 SE fixed-burn finding.

## Precision affects the apparent physics

[Identical-position checks](independent.json) used JAX 0.8.3 x64 and
[research 2.9.1](https://github.com/jjoshua2/verifier/tree/0cc96966e85493fce7f28d19c43e365bd15eec0d)
on the packaged state. All eight signs matched and the maximum log-amplitude
gap was 8.55e−11. On two positions the largest total-energy difference from double
was 5.51e−14 Ha for reverse-over-reverse automatic differentiation and 1.06e−6 Ha
for the independent finite difference of ψ. These are spot checks, without the
statistical gates of a score.

The original float trainer matched both signs and log amplitudes yet understated
the eight local energies by 519–643 µHa/e. See [training PR 62](https://github.com/jjoshua2/open-problems/pull/62)
for the build change, fresh cache filename and 16-position regression test.
On that separate, deterministic test, max float vs double gaps for N=69 and 113
went from 811.42 and 746.17 to 0.000063 and 0.000019 µHa/e. The fix changes
compiler flags together. It does not identify a single offending optimization.
[PR 62](https://github.com/jjoshua2/open-problems/pull/62) merged as `5e30150a`.
The [wider audit](PRECISION.md) found additional issues in 3D sampling and
second-order liquid energies. Test the exact build before trusting its rankings.

## Reproduce

Run in a fresh directory with the research dependencies, Linux x86-64, GCC 14.2,
JAX x64 on CPU, and absolute paths to the index (`INDEX`), open-problems clone
(`OP`), and quantum-many-body-leaderboard data checkout (`QMBL` at `83547da6`).
Use a trusted copy of the archived training code. The first command below extracts
the historical version to reproduce the float problem. Use PR 62 for new training.

```sh
set -eu
A="$INDEX/audit/heg113"
git -C "$OP" archive feb32fbdaeeee386b8d81034cb35e77aefdba446:qmbl-gas-rounds | tar -x
export JAX_PLATFORMS=cpu JAX_ENABLE_X64=true OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4
export PYTHONPATH="$PWD/train:$PWD:$INDEX/verifier"
python "$A/rebuild.py" "$QMBL/data"
for mode in fixed raw
do
  python "$A/contact_trial.py" raw.npz "$mode" "$mode-pilot" 750113 24 400 16
  python "$A/contact_trial.py" raw.npz "$mode" "$mode-warm" 750213 32 300 32 2300
done
python "$A/contact_probe.py" raw.npz "$A/params.npz" > contact.json
python "$A/independent.py" raw.npz "$A/params.npz" > independent.json
OMP_NUM_THREADS=3 python "$A/plain_trial.py" raw.npz "$A/params.npz" > plain.json
OMP_NUM_THREADS=5 python "$A/plain_trial.py" raw.npz "$A/params.npz" plain.json > extended.json
OMP_NUM_THREADS=8 python "$A/plain_trial.py" raw.npz "$A/params.npz" adaptive > adaptive.json
python "$A/check.py"
```

The starting seeds above apply to ordered starts and the next integer to uniform
starts. The plain run uses 750313. The extension must reproduce all 768 initial
energies and all initial acceptance fractions exactly. CPU or compiler changes
can change trajectories. Never join unrelated prefixes. The [archive check](check.py)
validates the stored results and the exact NPZ file. Its SHA-256 is
`26f5951fb5878125e87f9bfe921059283b175880425cf7bb255ff948401bd2b8`.
The other digest in each diagnostic covers sorted numeric fields and shapes.

## Handoff

Check [the submission status](../../claims/X-heg-113-verification.md)
before starting work. Inspect QMBL's two independent cards when both exist.
If ordinary warm-up fails, preserve the failure and diagnose it in a separate
run. Do not shorten the second sampler or use the capped gas kernel for this crystal.
