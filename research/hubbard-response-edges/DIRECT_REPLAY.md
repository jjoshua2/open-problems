# Replaying and checking the direct runs

Use a separate checkout of the research index. Start in `research/hubbard-response-edges`. All energies use t per site on periodic cells with U = 8 and zero diagonal hopping. The target is 42+42 electrons on 6×16 or 84+84 on 6×32.

## Archived data

The [raw archive](direct-archive.sha256) contains every kept configuration, component log magnitude, signed translated phase, local energy and sampled edge for both direct studies. The [single-position archive](single32_42359.npz) has SHA-256 `66f74b0f08bdf520690c3d34372b904533af17962d0da921b3b84fb8f3e29ae5`. The part numbered 0 also carries the proposal diagnostics and component selections, including the discarded blocks. Rows in the edge arrays refer to the full concatenated time axis. The `inverse` arrays contain signed bare-to-response ratios. Each row of [direct_chains.csv](direct_chains.csv) is an independently started chain. [Joint orbit replay](JOINT_REPLAY.md) describes the older fit samples.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE
sha256sum -c direct-archive.sha256
python3 direct_exact.py
python3 direct_stats.py
python3 direct_diagnostics.py
python3 step_curve.py check
python3 inverse.py check
python3 single_transfer.py
python3 rival.py
~~~

The first three Python commands need only NumPy and the files here. Use SciPy for the two fitted comparisons. To regenerate the training fit in a **copy**, run `python3 step_curve.py fit` and `python3 inverse.py fit`. The latter function uses the old samples for the coefficients even when invoked in check mode. Use [block instructions](BLOCKS.md) to repeat the finite controls. Versions here were Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and C++17 with the NumPy wheel's ILP64 OpenBLAS. Rounding, ordering or hardware changes may alter trajectories.

## The direct sampler

Write ψᵢ for each translated wavefunction including the fermion sorting parity, wᵢ > 0 for the window coefficients, A = Σ wᵢψᵢ and M = Σ wᵢψᵢ². At configuration x select i with probability wᵢψᵢ(x)²/M(x), shift to its frame, run two sweeps of its component kernel and undo the shift. The proposed transition K obeys detailed balance under M. Multiplying M(x) by the selection probability gives wᵢψᵢ(x)², and each component kernel is reversible under its own squared amplitude. Summing preserves equality of forward and reverse fluxes.

A component sweep uses one attempted local move per site. Each proposal chooses either an electron and a neighbor, or a site and a neighbor for an opposite-spin exchange with probability .30. Invalid moves stay put. The proposal is symmetric at fixed spin counts. Separate Metropolis tests for the determinant with Jastrow and for the response multiply to give the required ratio of squared amplitudes in forward versus reverse transitions. Two sweeps are a fixed power of the same elementary kernel. The implementation also checks incremental log magnitudes against fresh rebuilds.

Apply a final Metropolis test with acceptance min(1, R(y)/R(x)), where R = A²/(M Σ wᵢ). This targets A² with an ordinary direct average for the parent energy. The constant makes R at most one by Cauchy–Schwarz. The mixture coefficients alone do not predict the component frequencies under this corrected density. Retain repeated draws after rejections. We deduplicate only the expensive deterministic evaluations and expand back to all occurrences. Configurations with singular or nonfinite component evaluation stop the run.

Using component energies eᵢ per site, the parent local energy is e = Σ wᵢψᵢeᵢ/A. The Hamiltonian commutes with these translations. Every component is included. For a positive multiplier F use the [edge identity](THEORY.md) under A². The numerator per draw is e F² plus the sampled edge cost, and the denominator is F². On one random row per stride, sample a uniformly allowed hop. Its cost is

$$
\frac{\mathrm{stride}\,\mathrm{degree}(x)}{L}
(-H_{xy})\,\mathrm{sign}(A_x A_y)
\frac{r}{1+r^2}(F_x-F_y)^2,
\qquad r=\exp(-|\log|A_x|-\log|A_y||).
$$

All other rows contribute zero edge cost. The estimator uses each undirected edge in expectation via its two orientations. F is a deterministic function of the state. The random hop enters only the energy comparison. The absolute-cost column replaces signed costs with their magnitudes and remains subject to sampling error. The ratio estimates can have finite-sample bias. The SE is a delete-one-chain jackknife, equal to the standard error of chain means for the direct parent. It cannot rule out common equilibration bias.

[Exact checks](direct_exact.log) enumerate 36 and 64 states on periodic 4- and 8-site rings using full-support synthetic signed amplitudes. They check translation parity, both balance laws, row sums, stationarity, direct and filtered Rayleigh quotients. Largest error 4.45 × 10⁻¹⁶ or smaller. Omitting the endpoint correction produced stationarity errors .04876 and .03018. These are finite checks of the equations, separate from the production C++ tests.

## Fresh trajectories and standalone hosts

Copy the scripts into a clean directory with no generated output files. Keep the prior archives needed by the checks, including the 1619 and 1613 files. The input [hash list](fetch.py) fixes both public sources and weights. No submission checkout needs to be edited. For profiling, the two large runs shared CPU capacity. Drawing took 104 s and 542 s for 16 and 32 respectively, and component evaluation took another 212 s and 800 s. These times are not estimates for the standard scorer.

~~~sh
python3 fetch.py
bash build.sh
python3 pack_windows.py
python3 pack_inverse.py
python3 direct_hosts.py
export OMP_NUM_THREADS=4
for n in 16 32
do
    python3 direct_draw.py "$n"
    python3 direct_measure.py "$n"
    python3 inverse_data.py archived "$n"
    python3 inverse_data.py direct "$n"
done
python3 check_inverse.py
python3 single_transfer.py --draw
python3 direct_candidate.py
~~~

The [three-position build](pack_windows.py) produces `three32`. [pack_inverse.py](pack_inverse.py) produces `ratio16`, `ratio32` and `ratio_single32`. The latter code returns both signed amplitudes from each existing determinant calculation. The Python wrapper combines them after applying parity. It evaluates the bounded rational function in homogeneous coordinates so it never needs to divide by the corrected sum. Keep each generated host, C++ source and checkpoint together. [direct_candidate.py](direct_candidate.py) is a slow reference for the fitted energy-dependent step and requires the study directory. It calls the full component local energies for every requested amplitude.

## Isolated checks and remaining verification

[Host tests](direct_hosts.log) compared 256 singleton and batched configurations per host. On 16 parents each, explicit enumeration used 3,724 rows for #225 and 7,406 rows apiece for #287 and the triple. The worst energy discrepancy was 4.69 × 10⁻¹² per site or smaller. The initial call on 256 separate chain slots at once was killed before completing. Batches of eight plus complete connected lists succeeded. [Two-output tests](check_inverse.log) also check a sequence of neighboring proposals. The fitted-step [reference check](direct_candidate.log) compares 12 configurations per cell against independent piecewise interpolation.

The isolated `logpsi-check` used [research-stable](../../VERIFICATION.md) 71ff5a2be62c46ebd2417a82a247acbdadc0601e, upstream pin 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be. The [logs](direct-checks/) report zero phase mismatches. See [cache audit](CACHE.md) for the earlier one-row bug. The 6×16 and 6×32 instance JSON hashes were respectively `16cb7a47a5c5d0abac52ea062030c268368bff921fe457aeed76d4833fbdc87b` and `673849f45f1ae0468401cf99afb5808c2e46b4f1bb5d98568115482f53ce06d0`. The checkpoint hashes still match the open [#225](https://github.com/quantum-many-body-leaderboard/open-problems/pull/225) and [#287](https://github.com/quantum-many-body-leaderboard/open-problems/pull/287) rows of the [scope audit](../../audit/scope.csv). Both describe the warm-up fix. Neither was on the flagged status list at the time of checking.

With INDEX pointing to an up-to-date separate index checkout and INSTANCE to the current 6×32 JSON, use the verifier environment from [VERIFICATION.md](../../VERIFICATION.md). Example for the unfiltered triple after `direct_hosts.py` generates the independent reference:

~~~sh
python "$INDEX/verify.py" --pins
python "$INDEX/verify.py" logpsi-check --host-chunk 8 --instance-file "$INSTANCE" \
  --state python:three32/host_state.py:build --params three32/state.npz --configs refs32.npz
~~~

For a future full pair, use the state and params above in a clean directory with the standard sampler settings. The chunk of eight is for isolated amplitude checks. No reduced-sample result qualifies as a full pair. The [older incomplete run](pair-evidence/README.md) covered a different two-position state. It spent 59.8 minutes on warm-up alone and reached 8,192 of 131,072 samples in 4,669 s on its first sampler. No full pair was run here.
