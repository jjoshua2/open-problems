# <System> on <instance>

What the state is, in a few sentences: the ansatz, its size (parameters), how it was trained
(optimiser, steps, samples per step, symmetries used), and anything a reader needs to rerun it.
If the state starts from another entry's checkpoint, name that entry. If the code and the checkpoint
have different licences, say which is which (`state.licence` in `metadata.yaml` names both).

## Measurement

How `energy_per_site` and `sigma_per_site` in `metadata.yaml` were measured: sampler, number of
chains, burn-in, samples, how sigma was estimated. The raw output goes in `log.txt` next to this file,
together with the output of the verifier's `op_verify.py logpsi-check` (not needed for an MPS file).

## AI involvement

What the AI system did and what people did, in one or two sentences.

## Draft finite deterministic format (not yet evaluable)

For a finite variational calculation under RULES.md §8.3, use the separate draft
`deterministic.metadata.yaml` as `metadata.yaml`. State the actual finite Hilbert subspace,
physical basis dimension, all symmetry and truncation restrictions, Hamiltonian convention,
normalisation and how the **lowest** restricted eigenvalue (not merely a trial expectation)
is computed. Report QMBL per-site units as an exact quoted decimal string and declare the decimal precision, with no sampling sigma. Do not use an unquoted numeric scalar: binary floating conversion would erase meaningful digits before validation.
No checkpoint, measurement log or compute block is required by this format. If available,
include the reproducibility log and compute details. The fixed commit includes all inputs.
This format does not grant execution or acceptance: maintainers must not run or publish it
until a separate reviewed, isolated evaluator is enabled. No full-physical lower bound or
exact-state claim is implied by a finite variational result.
