# Follow-up on verifier evidence, December 26

Use the [agent commands](../../VERIFICATION.md) and [checkpoint audit](../../VERIFIER_AUDIT.md). A change in how a measurement is labeled does not change the energy. Keep old and new runs separate. Only QMBL can publish an official measurement.

## Which numbers changed

[PR changes](updates.csv) and [scope changes](scope_delta.csv) extend the [original scope](../scope.csv) through upstream PR #534. Replace on the key `pr,instance` and retain rows absent from the delta. This covers 435 PRs from jjoshua2, including the schema PR #88 and 444 energy entries. At the scan, 389 entries were open and 55 were closed, including merges. The historical [RESULTS table](../../RESULTS.md) still refers to the December 24 inventory. Its labels have been corrected separately.

- 23 PRs changed their reported numbers without changing anything under `state`, including the entry point, source URL and weight hash. Seven are in the flagged set. They are #48, #66, #74, #77, #115, #116 and #133. All seven now quote both seeds and the combined energy of the accelerated first-sampler runs. Retain the old estimates when analyzing why numbers changed. The largest of the seven shifts was +1.99 combined reported errors for #115. The comparison uses quadrature for scale and assumes no covariance.
- #16, #68 and the eight #86 entries were merged. #85 was closed without a merge. #527 and #530–534 added six HEG3D states, outside the two defects. The original 44 open checkpoints remain in scope.
- [QMBL PR #528](https://github.com/quantum-many-body-leaderboard/open-problems/pull/528) proposed results for 11 entries, including #85. The [measurement comparison](qmbl_528.csv) records the files at [b27040f](https://github.com/quantum-many-body-leaderboard/open-problems/tree/b27040f56418b01ebed576565530a0c29e447d1c), with each result's Git blob ID. All 11 match the PR code and checkpoint URLs and reported numbers. The proposal uses two `first` measurements of each state with v1.14.1. The [upstream scorer](https://github.com/quantum-many-body-leaderboard/verifier/blob/9e6849c0638d764c1d3d62969756640047bfc997/qrec_verify/score.py) had the susceptible discard call and its requirements pinned NetKet 3.22.4. The result JSON does not establish the effective warm-up at the runtime site. This caveat concerns the two lattice entries. #68 has an independent exact check and #85 has the sampling-free reference below.
- Publication was pending at this snapshot. Follow [the maintainer proposal](https://github.com/quantum-many-body-leaderboard/open-problems/pull/529) to keep PRs fixed once measurement begins. Record follow-up checks in the index. Use a new PR for an improved state.

## Accelerated evidence

[Archived combinations](accelerated.csv) link 55 entries to two scorecards each under [data/](../../data/). For every row, both files identified C++ acceleration and the first sampler. The scan reads the exact seeds named by `entry.json`. It checks both individual estimates, state hashes, qualifications, budgets, instance and variants. Extra scorecards are left out of the combination. In particular the original 3.1-sigma failure on #98 remains a failure. #47, #140 and #156 also have failed combinations. Check the state hash before applying an old failure to another checkpoint.

The matching rule for the December 24 tables uses the same PR and instance and checks both energy and error at the printed Q-04 precision. It found 36 successful combinations counted as ordinary verifier passes plus one already labeled failed. Six of those 36 returned `claim_ready: false` because the result lay below a projected or extrapolated estimate and the second sampler was missing. These were #19, #52, #66, #110, #115 and #133. The progress map used 26 of the 36. For the other ten, another PR supplied the displayed state. We also removed the passed label from six spin results with short warm-up and flagged five additional lattice rows that already had weaker evidence.

**#115 has conflicting descriptions.** Its [updated metadata](https://github.com/quantum-many-body-leaderboard/open-problems/pull/115/files) describes an unmodified scorer. Both [seed 2348977193](../../data/Q-04-57p40/score_2348977193.json) and [seed 3798032450](../../data/Q-04-57p40/score_3798032450.json) name the C++ evaluator for moves and kinetic energy. The seeds and combined energy match. Use the accelerated label for this number. The evaluator field identifies the method. It does not identify the binary revision.

Run the offline check before refreshing the index. It exits nonzero if either table credits a matching accelerated estimate or a known affected lattice measurement as a full verifier pass. It cannot determine the origin of arbitrary third-party measurements.

```bash
python "$INDEX/library/audit_evidence.py"
```

### Which kernel fits the historical runs?

The [replay helper](../../library/replay_tuning.py) reruns only the all-electron warm-up with the two [pinned builds](../sources.json), archived seeds, weights, cell and JAX FP64 Gaussian random stream. It follows [the accelerated loop](https://github.com/jjoshua2/open-problems/blob/ea71ce1ace96bb6ca8702ebbed02cd8bf25f66d9/research/fast-heg/vfast.py), including adaptation every 50 moves, using the candidate kernel for the initial amplitude too. For a match we require the same burn length and final step within 1e−12 relative tolerance. A mismatch can also arise from a different build, initial value or rounding.

The final step is determined by accumulated acceptance counts. Two different trajectories can have the same final step. Two matching seeds provide evidence for a particular move evaluator. They cannot certify the historical binary, the local kinetic energy used in production or convergence. The [fixed-configuration tests](../kernels.csv) and the [energy checks](../measurements.csv) address different questions.

```bash
python "$INDEX/library/replay_tuning.py" 39 --dir checks/39-fixed
python "$INDEX/library/replay_tuning.py" 39 --old --dir checks/39-old
```

## Independent references

### PR #85, 384-site Hubbard

The [pinned state](https://github.com/jjoshua2/qmbl-artifacts/blob/68555adfa58204176e6b44fda5df8758708e7ae8/hubbard-rect384/lattice_gutzwiller.py) has positive amplitude $q^D$ where $D$ counts doubly occupied sites and $q=\exp(-2)$. The [reference calculation](gutzwiller.json) encloses its expectation at **−0.199336183908284 per site** to the digits shown. This is the Rayleigh quotient of that particular trial state. It implies no claim that the state is the ground state.

| Source | Energy per site | Difference from reference in reported errors |
|---|---:|---:|
| Submission | −0.19891878 ± 0.00017082 | +2.44 |
| QMBL remeasurement proposed in #528 | −0.19903940 ± 0.00017810 | +1.67 |

This tests the error scale of a simple positive state. It cannot tell how much of either discrepancy came from initialization. The six open Hubbard checkpoints use different amplitudes.

With $L$ sites, $a$ particles of one spin and $b$ of the other, the unnormalized weight of overlap $d$ is $\binom{a}{d}\binom{L-a}{b-d}q^{2d}$. The potential energy is $U$ times the mean overlap. For a hop from an occupied to an empty site, the intervening $m$ orbitals carry a mean fermion sign

$$
\frac{\sum_k(-1)^k\binom{m}{k}\binom{L-2-m}{a-1-k}}{\binom{L-2}{a-1}}.
$$

Conditional on the overlap and the occupied sites of the hopping species, the opposite-spin endpoint occupancies are independent with probabilities $d/a$ and $(b-d)/(L-a)$. The directed-hop probability times the mean amplitude ratio is

$$
\frac{(a-d+d/q)(L-a-b+d+(b-d)q)}{L(L-1)}.
$$

Multiply by the fermion sign and signed hopping coefficient. Sum both directions and spins over the verifier's 768 periodic bonds. The [implementation](../../library/gutzwiller_reference.py) brackets the exponential between adjacent high-precision decimals and bounds the resulting polynomials with integer and rational arithmetic. Tests enumerate all basis states in eight small examples with different boundary signs and occupations. The formula relies on a constant reference amplitude, spin-block orbital order and no further Hamiltonian terms.

### PR #86, eight plane-wave states

The [checked state](https://github.com/jjoshua2/qmbl-artifacts/blob/68555adfa58204176e6b44fda5df8758708e7ae8/heg-planewave/heg_planewave_slater_parametric.py) is a product of two Slater determinants. The [reference helper](../../library/plane_wave_reference.py) checks the submitted weight hashes and both occupied sets, allowing column permutations. All eight are exact matches to the verifier's closed-shell orbitals. Its Hartree–Fock formula gives a reference for these trial states without Monte Carlo. The submissions differ by at most 1.06 reported errors, and QMBL's proposed remeasurements differ by at most 1.97. See the [per-cell values](qmbl_528.csv).

### Reproduce

Use the [index environment](../../VERIFICATION.md) and a new working directory outside this branch. The runner now accepts the [closed historical inputs](closed_inputs.csv) for #64 and #85 as well as the original queue. The historical #64 t-J state remains provisional.

```bash
python "$INDEX/library/gutzwiller_reference.py" "$(python "$INDEX/library/recheck.py" 85 --prepare)"
python "$INDEX/library/plane_wave_reference.py"
python "$INDEX/library/test_gutzwiller_reference.py"
```

## New runs

These attempts started on the [pinned research-stable 2.1 build](https://github.com/jjoshua2/verifier/commit/71ff5a2be62c46ebd2417a82a247acbdadc0601e). Each uses the original submitted state and the pinned problem file. The archive removes host names and shortens working paths. These runs omit a separate `--configs` file.

- [Step replays](tuning.csv) and [per-chunk acceptance counts](trajectories.json) compare archived warm-ups under both kernels. Only completed two-seed comparisons are tabulated. Both seeds for each of #39, #48 and #249 reproduced the corrected step exactly. Every old step differed.
- [NetKet windows](netket.csv) and [raw cards](spin_cards.json) use the actual packaged JAX state and the verifier's second sampler. Each window retains 64 draws per chain. Use the same seed and chain count while changing the requested warm-up. This deliberately reproduces the short length on a working sampler. It cannot reconstruct the random stream of an earlier NetKet version. The 16-chain #183 short-minus-long result was −0.000600 per site. Its sign differed from the earlier staged-acceptance test. Both windows warned about chain count, mixing, effective sample size and tails. Four-chain windows fail the chain-count gate by design. Keep their other failures and warnings visible. There is no independent error estimate for a paired difference in these marginal scorecards.
- The [full #39 attempt](39-pair.json) uses seeds 98603901 and 98603902. The [initial #85 attempt](85-pair.json) stopped without a score after 6,144 samples during a memory exhaustion event. The [#85 restart](85-8192-pair.json) kept the seeds 98608501 and 98608502 and raised the chunk size from 128 to 8,192 so that NetKet could split the connected configurations. Discard incomplete measurements. No checkpoint or PR has been promoted from these diagnostics.

To reproduce the #183 comparison on the original release, use the index revision [08836dd](https://github.com/jjoshua2/open-problems/tree/08836dd27ce1baea26a7fb7423fb62af8a6fa1ab). Work in a fresh directory.

```bash
D="$(python "$INDEX/library/recheck.py" 183 --prepare)"
for BURN in 16 4096
do
  python "$INDEX/verify.py" score --instance-file "$D/instance.json" \
    --state "jax:$D/state.py:build" --params "$D/params.npz" --second \
    --spin-burn "$BURN" --spin-chains 16 --min-samples 1024 --chunk-size 256 \
    --seed 98618301 --max-hours 2 --out "183-$BURN.json"
done
```

For #245, #246, #325, #343, #344 and #429 the planned diagnostic budget is four chains with 256 samples total, chunk size 128 and seed `98600001 + 100 × PR`. Record both cards even when they fail. The score command returns 3 on a failed check. Run a full `pair` before using an estimate as evidence of precision.
