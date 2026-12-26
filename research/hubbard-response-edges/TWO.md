# Can two stripe positions suffice on 6×32?

This is an exploratory follow-up to the [primary filter test](README.md). The state for #287 breaks translation symmetry. Keep its exact parameters and add just the adjacent translate, including fermion sorting signs,

$$
\Phi(x)=\psi(x)+s_1(x)\psi(T_1x).
$$

It requires two evaluations of the original host per amplitude. This is a partial sum. It does not restore the full translation symmetry. Projecting all eight shifts and retaining two neighbors are **separate candidate states**. Neither uses the local-energy multiplier.

## Why it might work

On the eight translated copies, the squared Fourier response is $|1+e^{ik}|^2=4\cos^2(k/2)$, with $k=2\pi m/8$. At $m=0,1,2,3,4$ its weights relative to zero are 1, 0.854, 0.5, 0.146 and 0. The [701 momentum decomposition](sectors.csv) found very similar per-site energies in the first two sectors on 6×32, −0.759188(321) and −0.759232(298), with higher energies near the zone boundary. A two-term sum attenuates those expensive sectors while retaining much of the low-momentum norm. The ordering of the lowest two sectors is unresolved.

## Test and decision

After seeing the 701 spectrum I screened separations one, two, three and three or eight consecutive positions. Two adjacent terms were the cheapest clear signal. The single-copy and summed energies were evaluated together by averaging **both** sides of the comparison over the same orbit. For each cyclic starting index $j$ use the sum of signed amplitudes $A_j$ for the chosen positions, and the corresponding sum $B_j$ of signed Hamiltonian actions. With $D=\sum_j v_j^2$ the energy is the ratio of the sample sums of $\sum_j A_j B_j/D$ and $\sum_j A_j^2/D$. Every draw thus evaluates the same desired state after a uniform translation of the proposal. Use whole chains for uncertainties.

Only the adjacent and eight-term sums were taken forward on the other seeds. These two sample sets were already used for the primary filter, and their translated energies beyond the unshifted direction were computed after selecting this follow-up. Treat this as secondary evidence. The 701 result is excluded from the pooled follow-up.

| Comparison with 6×32 single, positive gain in millionths of t/site | 701 screen | 735 | 791 | 735 and 791 |
|---|---:|---:|---:|---:|
| Adjacent two | 128 ± 28 | 179 ± 41 | 181 ± 47 | **179 ± 31** |
| All eight | 151 ± 119 | 424 ± 153 | 431 ± 126 | **427 ± 98** |

**Prioritize two adjacent positions for full verification.** This candidate cleared three chain SEs on both held-out runs. In the pooled data its first and second halves gained 178 and 181 millionths. Leaving out any one chain retained at least 169 millionths. Pooled parent and candidate energies were −0.758599(196) and −0.758779(193). The orbit weight ESS fraction was 0.994, which ignores time autocorrelation. This orbit-averaged single estimate differs from the directly sampled one in the primary filter test. They estimate the same parent energy using different averages.

All eight terms had the larger estimated gain on the pooled sets. Seed 735 cleared only 2.76 SEs. The 701 and pooled estimates are also separated by about 1.8 combined SEs. Keep this as a higher-cost lead. Its pooled candidate energy was −0.759026(203). A head-to-head test against the two terms is appropriate if cost permits.

[Results](translations.csv) and [all extra translated evaluations](translations.npz). For 6×16 the live baseline already uses all eight terms. A two-term comparison with its old single copy cannot be counted as a new gain. Do not add these estimates to the gains of the bounded step. The combined state has not been tested.

## Isolated verifier diagnostic

The packed two-position host [passed the reference check](logpsi.json) on **128 configurations** using the bundled research verifier at [index 50cf5e0](https://github.com/jjoshua2/open-problems/tree/50cf5e00af58e0b854b73fd7415880846e62e6e9/verifier). Research revision `a634f183511ade81d944d36e5c57b7dbe99a7556`, upstream pin `83528b6fd8fe40032b6ff8f5d33c30b8a3db42be`. Python 3.13.5 with the pinned research packages. The verifier used its isolated child process. Maximum absolute log-magnitude discrepancy 4.11e-12, phase discrepancy zero. The comparison checks the wrapper and translation signs against the precomputed orbit of the same evaluator family. It is a fixed-input check, not a measurement of energy or of the full sampler.

The tested instance SHA-256 was `673849f45f1ae0468401cf99afb5808c2e46b4f1bb5d98568115482f53ce06d0`. Reference fixture SHA-256 `94134c796a93027b4f87f3519e38e5978469e15d24a692d82438e68b7055681f`. The fixture can be regenerated with [reference.py](reference.py) and the numeric archives. The translated archive has SHA-256 `31d19590a37189efb35168eb2e14b163300eccb5bb6c813b10111680dc05f7fb`.

## Faster version of the same state

For full verification use the [grouped implementation and checks](GROUPED.md). This page reproduces the original two-term baseline. The faster version improves how connected configurations share a parent. The wavefunction is the same.

## Reproduce the state

From this study's folder on Linux with g++ and the compatible NumPy wheel, run

~~~sh
python3 two.py
python3 pack_two.py
python3 reference.py
bash build.sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 check_two.py
~~~

The first command replays the comparison without compiling. To regenerate the additional data from scratch, complete `bash reproduce.sh` and run `python3 two.py --resample`. The packer checks the original inputs and creates `two-shift/host_state.py`, `two-shift/fast_host.cpp` and `two-shift/state.npz` locally. It takes the shift-aware host from #225, evaluates terms 0 and 1 only and preserves the original period-eight tables and the exact file hash from #287. No fitted parameters change. Use a fresh destination for any other experiment. The [builder at the tested revision](https://github.com/jjoshua2/open-problems/blob/50cf5e00af58e0b854b73fd7415880846e62e6e9/research/hubbard-response-edges/pack_two.py) uses pinned files.

[Direct connected check](check_two.py) evaluates signs and sums over all allowable kinetic hops on a fixed set of inputs. The reference fixture for the scorer contains 128 configurations and two signed host amplitudes from the stored orbits. The generated two-position wrapper has SHA-256 `4677ec429160454b44d18f02231b016a556e204b75aa319e8b82e470470740d2`. The unchanged weight file has SHA-256 `884d7033dbfe84c807f7465ef36f1ad617b793c7024495cff5750ffa1911126a`.

The [original #287 run notes](https://github.com/quantum-many-body-leaderboard/open-problems/pull/287) report 1.5 and 1.9 hours per run on four cores for one copy. Two positions call the host twice. Linear scaling would be close to the four-hour limit on that setup. Full runtime depends on the machine, grouping of connected rows, sampling, node handling and compilation. Use the full verifier before deciding on a submission.

Read [the current verification procedure](../../VERIFICATION.md) first. For the full run, set INDEX to the absolute root of the pinned research-index checkout and INSTANCE to the current instance JSON for `Hubbard/rectangular-6x32_192_P_84_8`. Set CHECK to a fresh JSON file and OUT to a fresh directory path. The reference script downloads [the pinned instance](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/blob/8f93cdc52874c5da118c520485f6ce9b5d2eda16/data/Hubbard/rectangular-6x32_192_P_84_8.json) as `instance32.json`. Check the reference rows against the current one before a measurement. From the study directory, with the scorer's environment installed, the commands are

~~~sh
python "$INDEX/verify.py" --pins
python "$INDEX/verify.py" logpsi-check --instance-file "$INSTANCE" \
  --state python:two-shift/host_state.py:build --params two-shift/state.npz \
  --configs reference.npz --out "$CHECK"
python "$INDEX/verify.py" pair --instance-file "$INSTANCE" \
  --state python:two-shift/host_state.py:build \
  --params two-shift/state.npz --dir "$OUT"
~~~

A verifier pair has not been run for this candidate. The time budget, node behavior, effective mixing and tail checks still need verification.
