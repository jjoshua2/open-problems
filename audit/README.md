# Reading the verification archive

Start with the [findings and commands](../VERIFIER_AUDIT.md). This directory is a snapshot. Check `pr_head`, the code commit and the SHA-256 of the actual parameters before carrying evidence forward.

| File | Contents |
|---|---|
| [scope.csv](scope.csv) | One submitted instance per row, including the 13 closed historical entries checked. A negative screen is not a proof of correctness. |
| [checkpoints.csv](checkpoints.csv) | Reproduction inputs for 21 open HEG states, 24 flagged open lattice states and two exact controls. The host states need a clean source worktree because they compile sibling files. |
| [kernels.csv](kernels.csv) | Eight identical positions per checkpoint. Absolute differences are maxima, phase is wrapped in radians, kinetic energies are totals in hartree. Empty fields indicate missing comparisons. |
| [sources.json](sources.json) | SHA-256 of each compiled or imported file used by the HEG replay helper, keyed by kernel commit. |
| [warmup.csv](warmup.csv) | First and final cumulative blocks in the first available log per flagged lattice state. Empty shifts indicate no intermediate block. |
| [measurements.csv](measurements.csv) | One row per completed sampler. Combined values appear on both rows for convenience. Never pool rows across versions or count repetitions as fresh seeds. |
| [spin.csv](spin.csv) | Independent sampling checks with real warm-up. Standard errors are from between-chain variation. |
| [runs/](runs/) | Pair plans and outputs, including the initial #67 refusal, single-card flags before the fix, and separate independent diagnostics. |

## Reproduce a result

The index includes everything needed to launch an archived standard pair after installing dependencies. It fetches large state files into a separate cache. Run [the helper](../library/recheck.py) with `--prepare` to verify checksums, or pass a fresh `--dir` to measure. Use fresh seeds for new evidence. The archived seeds reproduce the attempt.

The HEG probes used NumPy's default random generator with seed 913, uniform fractional coordinates of shape (8, 2N), multiplied by the square cell length in bohr. The position hash covers the contiguous FP64 array in row order. A paired old-versus-new difference alone cannot identify a correct kernel. Use the JAX columns to check the direction. An amplitude-only pass cannot rule out a kinetic error. The two kernel revisions and exact sources are in [the replay helper](../library/replay_heg.py). Both the fixed and old replay of #39 were also run through the bundled command.

The Q-04 columns connect a published table update with the latest commit on that PR at or before the update whose metadata was inspected. The checkpoint hash is compared to the submitted one. An author may have started measuring earlier. This reconstruction cannot recover the binary used. A missing match does not imply that the state was never measured.

The spin checks use the seeds `60901100 + PR` and the next integer for two equal groups of independent chains. Each chain begins with a random zero-magnetization state. [The diagnostic](../library/spin_sensitivity.py) rebuilds the sampling code and computes the local-energy comparison in the pinned verifier. Report every chain. Its defaults are chosen to reproduce the sampling checks here. A four-chain result can have a particularly uncertain error estimate.

## Experimental HEG implementation

[The archived change](accelerated.patch) records how the accelerated CPU estimates were made. It is outside the release and only documents this experiment. The base code was research-stable [4c7e2193](https://github.com/jjoshua2/verifier/tree/4c7e21937ea607fd7828c640d481c4cb4bdcea1c). The plan identifies that base commit. The scorer's source digest differs because of this change, and the cards have a CPU pilot version string. In the CPU archive the original runner's success field describes the experimental procedure only. Use the unmodified bundle when rechecking. No pilot or fixed-position result qualifies as a standard pair.

The experiments used Python 3.13, JAX 0.8.3, NetKet 3.23.0, CPU and FP64. Each plan has full package versions. The CPU pilot chose the same proposals as the corresponding research sampler using its random-key stream. It substituted the pinned SJB engine for log amplitudes in Metropolis moves and for local kinetic energies. It retained the independent evaluations needed for the repeat and physics gates. The sampled kinetic check uses absolute error divided by the larger of one and the absolute reference, with limits 1e−6 for kinetic energy and 1e−7 for the gradient estimate. An accepted run still needs examination of its mixing diagnostics.
