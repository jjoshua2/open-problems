# Full research verification at rₛ = 40

**The wider square state passed the two-sampler research check.** The
difference from the archived #39 score is only 0.95 combined standard
errors. Keep the existing record and submission unchanged. The cubic and
earlier square attempts remain unresolved.

These notes transcribe the completed pair output read before the compute
workspace went offline. The original scorecards and entry were still on
that machine. The saved [run plan](pair-square/plan.json) identifies the
inputs. A new run with archived outputs is needed for an auditable pair.
Only QMBL can provide an official measurement.

## Polarized square with 21 electrons

[The new source](square.py) has SHA-256
`178bcd3cd5c834734a0d1fe91b7086f5be68e3c2407f27e23425ce4784882e8c`.
It uses the unchanged [#39 checkpoint](../inputs.json) with SHA-256
`c66b5f4bf509cf570346433c9820421f4e29cfb898f08f67ae1f9022968e3a94`.
Both states share the short state hash `c3bce81efdab94da`. Check the
source digest as well as the weights before comparing any pair.

Each sampler used 128 chains, 65,536 production draws and 21 proposals
per draw. Energies and standard errors below are in Ha per electron.

| Moves | Seed | Burn moves | Step | Energy | Standard error | Max R-hat | Wall seconds |
|---|---:|---:|---:|---:|---:|---:|---:|
| Collective | 82172739 | 2,000 | 2.738 | −0.024498166562066333 | 5.320326761981667e−7 | 1.0112 | 4,093.69 |
| Single electron | 464244947 | 42,000 | 15.09 | −0.024499205591009546 | 5.728370541335436e−7 | 1.0144 | 1,919.46 |
| Combined | | | | −0.02449864775601839 | 3.898318869394988e−7 | | |

Both samplers qualified with R-hat warnings. Both passed the nine physics
checks and reported no HEG advisories. The pair reported 1.329 standard
errors of disagreement and no problems, unreliable uncertainties, capped
burn-ins, skipped kernel checks or nonfinite fields. The process exited
successfully. The total energy was −0.5144716028763862 ± 0.00000818646962573 Ha.

### Which comparison matters?

* The instance snapshot listed a VMC result of −24,462.73 µHa/e. The
  verifier's `new_record` flag referred to that comparison. The new
  estimate was lower by 35.92 µHa/e.
* The [archived research pair for #39](https://github.com/jjoshua2/open-problems/blob/6c9c1ae41d17e041f6c44a0e7441445898343c94/audit/followup/39-v22-pair.json)
  gave −24,498.109 ± 0.408 µHa/e on different seeds with version 2.2.
  The new estimate was −24,498.648 ± 0.390 µHa/e. Subtracting the latter
  from the former and adding the independent sampling errors in quadrature
  gives **+0.539 ± 0.564 µHa/e**. It falls short of two standard errors.
  The verifier versions and instance digests also differ.
* The [shared-configuration comparison](README.md#what-worked-in-the-square)
  gave +0.787 ± 0.015 µHa/e relative to the same parent. It estimates
  a difference directly and cancels much of the sampling noise. Keep that
  result separate from the two independent absolute estimates.

## Interrupted work

The last observed progress on each first sampler is listed below. No
completed card was recovered for either job. Both need a complete pair.

| State and plan | First seed | Draws seen of 65,536 | Time shown at last progress | Reserved second seed |
|---|---:|---:|---:|---:|
| [Cubic 7+7, radial3.py](pair-radial3/plan.json) | 2656257372 | 61,440 | 6,034.1 s | 3458653629 |
| [Earlier square, harmonics.py](pair39/plan.json) | 875161355 | 53,248 | 10,752.7 s | 2886233328 |

The separate derivative checks on the density refits also remain open.
The square refit reached the sign and log-amplitude comparison before
memory pressure interrupted the derivative test. The cubic refit check
had yet to start. Repeat the [density workflow](README.md#reproduction),
including `python followup/adapt.py check-38` and
`python followup/adapt.py check-50`, one process at a time.

## Replaying the recorded plans

Use a clean checkout of the experiment at
[87a0238](https://github.com/jjoshua2/open-problems/tree/87a0238483db35be59ebc7d84b428dd487c2745d/research/heg-residuals-25).
Set `INDEX` and `INDEX26` to the absolute paths of separate worktrees of
[the 2.6.2 index](https://github.com/jjoshua2/open-problems/tree/0b3c3461204f497d108d68b07ee429789c6c20da)
and [the earlier 2.6 index](https://github.com/jjoshua2/open-problems/tree/8e8714dac553594fdf3704e647bd327490e19f9b).
Match the dependencies recorded in the plans. From the experiment checkout
run the following commands separately and save each output directory
before starting the next run.

```bash
cd research/heg-residuals-25
export JAX_PLATFORMS=cpu OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python prepare.py --screens
cp 39/qmbl.json 39/current.json
cp 51/qmbl.json 51/current.json

python "$INDEX/verify.py" pair --instance-file 39/current.json \
  --state jax:followup/square.py:build --params 39/params.npz \
  --chunk-size 4 --heg-workers 4 --heg-residuals --max-hours 24 \
  --seeds 82172739 464244947 --dir replay-square

python "$INDEX/verify.py" pair --instance-file 51/current.json \
  --state jax:followup/radial3.py:build --params 51/params.npz \
  --chunk-size 4 --heg-workers 4 --heg-residuals --max-hours 24 \
  --seeds 2656257372 3458653629 --dir replay-radial3

python "$INDEX26/verify.py" pair --instance-file 39/current.json \
  --state jax:harmonics.py:build --params 39/params.npz \
  --chunk-size 64 --heg-residuals --max-hours 24 \
  --seeds 875161355 2886233328 --dir replay-harmonics
```

The files named `current.json` in these plans were byte-identical to the
[recorded snapshots](../inputs.json). Stop if preparation reports a digest
change. A changed instance needs a separate plan. Hardware and software
can affect replay. Reusing seeds supplies no independent evidence.
Retain all warnings and failed attempts alongside successful outputs.
