# Crowded starts for QMBL #656

[QMBL #656](https://github.com/quantum-many-body-leaderboard/open-problems/pull/656)
is the fully polarized 113-electron floating crystal at rs 75. The examples
in [draft verifier PR 28](https://github.com/jjoshua2/verifier/pull/28) for
113 electrons were at rs 20, 30 and 40. The frozen rs 75 state needs its own
test. The PR looks for clusters of electrons with unexpectedly high probability
density, which can be hard to find from ordinary starts.

## Evidence

**Clear on this seed, close to a warning.** [The raw diagnostic](crowding656.json)
reports 52 dispersed clusters, 76 below the low-amplitude cutoff, zero
borderline and zero hidden out of 128. The highest final log amplitude
in the low group was −2094.9003. The warning cutoff was −2094.7576,
just **0.1427** away. Another seed could warn. The ordinary median was
−2051.9681. Final sign comparisons agreed on all 16 selected positions.
The maximum absolute log discrepancy was 7.30 × 10⁻⁸ or less. The
test took 840 seconds including input checks on three shared OpenMP
threads. This is a diagnostic on the frozen state. Keep the [original
energy and warnings](MEASUREMENT.md) and wait for both organizer measurements.

## Scope

This is one [reserved diagnostic](../../claims/X-heg-656-crowding.md)
using [the draft's cluster routine](https://github.com/jjoshua2/verifier/blob/c7e8c623e18421dd4e6cddecef6a31365cea3d98/qrec_verify/heg_crowding.py).
We pooled the final 128 positions per [measurement](MEASUREMENT.md) and used
the full 131,072 log amplitudes for the ordinary range. The inputs passed
an exact comparison of all energies with [ordered](ordered.npz) and
[uniform](uniform.npz) archives. The strict double evaluator agreed with
the recorded log amplitudes at all 256 endpoints within 8 × 10⁻¹². The
JAX check on 16 of these matched signs and agreed within 8 × 10⁻¹¹.

Start from the half of the pooled endpoints nearest the median log amplitude
(68 ordered and 60 uniform). Squeeze one cluster per chain, from four to
113 electrons at factors 0.60, 0.40, 0.25 or 0.12. Use seed 7511328 with
the draft's separate adaptive walks. Both production schedules give the
same initial length of 1,000 moves. Only a borderline outcome extends it
to at most 4,000. The JAX endpoint check covers the union of the eight
largest final amplitudes and the eight largest neighbor counts.

The endpoint set differs from a scorecard's full trajectory of compression
samples. The pooled check cannot replace separate checks on each sampler.
This tests density in the regions reached. It cannot estimate their total
probability or exclude undiscovered modes. The original tail and mode
warnings, uncertainty label and pending submission are unchanged.

## Replay

Use the [strict rounds engine](../bcc64/REPLAY.md) and its unchanged
`state.py` at `b306f836`. Set `DRAFT` to a separate verifier checkout at
`c7e8c623e18421dd4e6cddecef6a31365cea3d98` and `STRICT` to the extracted
`qmbl-gas-rounds` tree. The tested `libgas2d-strict.so` SHA-256 is
`0de8e94cc92caa58d37776d383cb80bf6dade29c084ef736ac48cec72f6c9112`.
Run in a new directory with Python 3.12, JAX 0.8.3 and NumPy 2.5.3.

```sh
A="$INDEX/audit/heg113"
export PYTHONPATH="$STRICT/train:$STRICT:$DRAFT"
export JAX_ENABLE_X64=true JAX_PLATFORMS=cpu
export OMP_NUM_THREADS=3 OMP_WAIT_POLICY=passive OPENBLAS_NUM_THREADS=1
cp "$A/hosts656.npz" .
python "$A/crowd656.py"
```

[hosts656.npz](hosts656.npz) stores positions, final amplitudes, indices
and the original reference statistics. To rebuild this archive from
the two complete local outputs of [production.py](production.py), pass
their paths in order (ordered, uniform) to [crowd656.py](crowd656.py).
The small public energy series omit positions. No fitting uses these samples.
