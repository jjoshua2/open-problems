# Reading the verification archive

Read the [follow-up](followup/README.md) for current PR changes, accelerated card matches, independent references, replayed warm-ups and new runs. The [follow-up queue](followup/queue.csv) supersedes the status snapshot for new work. Open #39 and closed #64 and #85 now have passing research-stable 2.2 pairs. Original evidence below retains the earlier snapshot.

Start with the [findings and commands](../VERIFIER_AUDIT.md). This directory is a snapshot. Check `pr_head`, the code commit and the SHA-256 of the actual parameters before carrying evidence forward.

| File | Contents |
|---|---|
| [status.csv](status.csv) | One row per pinned checkpoint. The status column separates 44 open rechecks, two closed historical states and two exact controls. The index snapshot, PR measurements and fresh estimates are separate. Read protocol, error_method and warnings before comparing them. Only the two exact controls have standard_pair_passed set. |
| [scope.csv](scope.csv) | One submitted instance per row, including the 45 closed historical entries checked. A negative screen is not a proof of correctness. |
| [checkpoints.csv](checkpoints.csv) | Reproduction inputs for 20 open HEG states, two closed HEG states, 24 flagged open lattice states and two exact controls. [Host sources](host_sources.json) pin all C++ inputs for the six Hubbard reruns. |
| [kernels.csv](kernels.csv) | Eight identical positions per checkpoint. Absolute differences are maxima, phase is wrapped in radians, kinetic energies are totals in hartree. Empty fields indicate missing comparisons. |
| [sources.json](sources.json) | SHA-256 of each compiled or imported file used by the HEG replay helper, keyed by kernel commit. |
| [reported_warnings.csv](reported_warnings.csv) | Distinct Hill estimates and split R-hat values printed in the archived PR materials. Blank fields mean the value was unavailable in that format. These are historical warnings, independent of the new checks. |
| [warmup.csv](warmup.csv) | First and final cumulative blocks in the first available log per flagged lattice state. Empty shifts indicate no intermediate block. |
| [warmup_contrast.csv](warmup_contrast.csv) | Paired 64-draw windows, with identical seeds and starts. The initial run counts identical consecutive sampled configurations, including the first. |
| [heg_sensitivity.csv](heg_sensitivity.csv) | Corrected all-electron screens. Inspect R-hat, chain and block errors. Each JSON contains the FP64 amplitude and phase check on all 128 retained positions. |
| [measurements.csv](measurements.csv) | One row per completed sampler. Combined values appear on both rows for convenience. Never pool rows across versions or count repetitions as fresh seeds. |
| [spin_blocks.csv](spin_blocks.csv) | Standard errors at several block widths in retained draws, the between-chain error and the shift computed both ways. The largest error is a sensitivity scale only. |
| [spin.csv](spin.csv) | Independent sampling checks with real warm-up. Standard errors are from between-chain variation. |
| [hubbard.csv](hubbard.csv) | Independent checks with 256 warm-up sweeps. The ratio estimate on #254 uses all target log amplitudes and local energies from the bundled verifier. |
| [Retained HEG checks](followup/README.md#kinetic-energy-on-saved-samples) | Saved configurations and independent kinetic-energy comparisons on 26 susceptible checkpoints. |
| [Spin memory checks](followup/README.md#spin-batching-on-research-stable-26) | Single tempering sweeps and all physical-chain checks on #183, #343 and #344. No energies. |
| [Ising controls](followup/README.md#exact-ising-energies-and-sampling-verdicts) | Full 2.6 runs, an unbatched comparison on #68 and exact enumeration of both states and the second sampler. |
| [runs/](runs/) | Pair plans and outputs, including the initial #67 refusal, single-card flags before the fix, and separate independent diagnostics. |

## Reproduce a result

The index includes everything needed to launch an archived standard pair after installing dependencies. It fetches large state files into a separate cache. Run [the helper](../library/recheck.py) with `--prepare` to verify checksums, or pass a fresh `--dir` to measure. Use fresh seeds for new evidence. The archived seeds reproduce the attempt.

The HEG probes used NumPy's default random generator with seed 913, uniform fractional coordinates of shape (8, 2N), multiplied by the square cell length in bohr. The position hash covers the contiguous FP64 array in row order. A paired old-versus-new difference alone cannot identify a correct kernel. Use the JAX columns to check the direction. An amplitude-only pass cannot rule out a kinetic error. The two kernel revisions and exact sources are in [the replay helper](../library/replay_heg.py). Both the fixed and old replay of #39 were also run through the bundled command.

The Q-04 columns connect a published table update with the latest commit on that PR at or before the update whose metadata was inspected. The checkpoint hash is compared to the submitted one. An author may have started measuring earlier. This reconstruction cannot recover the binary used. A missing match does not imply that the state was never measured.

The spin checks use the seeds `60901100 + PR` and the next integer for two equal groups of independent chains. Each chain begins with a random zero-magnetization state. [The diagnostic](../library/spin_sensitivity.py) rebuilds the sampling code and computes the local-energy comparison in the pinned verifier. Report every chain. Its defaults are chosen to reproduce the sampling checks here. A four-chain result can have a particularly uncertain error estimate. The archive recomputes both halves of every spin chain from the saved draws. This fixes an empty last segment in the optional early/late summaries for #412, #414 and #415. The means, samples and original between-chain errors are unchanged.

## Lower-memory kinetic checks

The [trace helper](../library/kinetic_trace.py) uses forward directional derivatives of the real log amplitude. It sums minus one half of the second derivative plus the square of the first derivative along each Cartesian axis. It does not allocate the full matrix of second derivatives. This identity applies away from nodes for the real-valued states in this archive.

For the capped flows the packaged function inverts an eight-step map. Write the forward map as $F$, recovered position as $q$, cell length as $L$, position in bohr as $y$ and one basis direction as $e$. Differentiate $F(q(t))=(y+t e)/L$. Solve for $u=q'(0)$ and $v=q''(0)$ using $D F u=e/L$ and $D F v=-D^2 F[u,u]$. The second derivative at zero can then be evaluated on the polynomial $q+t u+t^2 v/2$, retaining all explicit dependence on $y+t e$. This also checks the inverse residual and the matrix inverse. The original diagnostic compared the exposed value to the corrected amplitude, which had already been checked against the packaged state. The reusable helper compares it directly to the original function. A nonlinear toy example compares both implementations against a full reference Hessian.

## Independent Hubbard implementation

The C++ inputs are listed by commit and SHA-256 in [host_sources.json](host_sources.json). The native sampler uses `wrun` for the paired state and `crun` for the determinant. The retained CPython-host checks use the submitted occupation convention, down first. The research verifier constructs its own operator and sums the complex amplitude ratios on the connected states. A run is kept only if every checked total local energy agrees within 1e−5 and log amplitudes agree within 1e−6. On #254 the proposal and target differ by construction, so we instead use the verifier for every target energy and the squared amplitude ratio. Its reported effective weight count ignores Markov-chain dependence.

## Reduced HEG checks

Use [heg_sensitivity.py](../library/heg_sensitivity.py) on a pinned checkpoint after checking the kernel. The archive used the same compiled builds as the fixed-position probes. Before sampling, the kernel had to reproduce all eight saved amplitudes, phases and kinetic energies to 1e−12 absolute plus relative tolerance. The helper uses a fresh build. Both retain the binary hash and the digest of sampled positions. Floating-point differences across CPUs may change the later Markov trajectory. The sampled reference comparison covers the log amplitude and wrapped phase. The independent kinetic reference is on the fixed positions. Reduced runs have no qualification or record status.

## Experimental HEG implementation

[The archived change](accelerated.patch) records how the accelerated CPU estimates were made. It is outside the release and only documents this experiment. The base code was research-stable [4c7e2193](https://github.com/jjoshua2/verifier/tree/4c7e21937ea607fd7828c640d481c4cb4bdcea1c). The plan identifies that base commit. The scorer's source digest differs because of this change, and the cards have a CPU pilot version string. In the CPU archive the original runner's success field describes the experimental procedure only. Use the unmodified bundle when rechecking. No pilot or fixed-position result qualifies as a standard pair.

The experiments used Python 3.13, JAX 0.8.3, NetKet 3.23.0, CPU and FP64. The pair plans record package versions. The CPU pilot chose the same proposals as the corresponding research sampler using its random-key stream. It substituted the pinned SJB engine for log amplitudes in Metropolis moves and for local kinetic energies. It retained the independent evaluations needed for the repeat and physics gates. The sampled kinetic check uses absolute error divided by the larger of one and the absolute reference, with limits 1e−6 for kinetic energy and 1e−7 for the gradient estimate. An accepted run still needs examination of its mixing diagnostics.
