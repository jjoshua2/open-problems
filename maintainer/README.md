# Maintainer flow

How QMBL turns a pull request into a listed entry. Contributors do not need any of this.

0. **Welcome.** When a pull request from outside the organisation opens,
   `.github/workflows/welcome.yml` thanks the author and says what happens next (once per pull
   request) and labels it `in review`. Set `measuring` when the re-measurement starts; the arena on
   qmbl.org shows these steps.
1. **Format.** CI (`.github/workflows/validate.yml`) runs `scripts/validate.mjs` on the pull
   request. Nothing else happens until it passes. A pull request from a new GitHub account waits
   for "Approve and run" on the pull request page before CI starts.
2. **Limits.** One live entry per system and instance, and one per checkpoint and instance (CI
   checks both). Each of the two
   measurements runs at most 4 GPU-hours (`<max hours>` = 4 below).
3. **Re-measure** on a GPU host with a checkout of the [verifier](https://github.com/quantum-many-body-leaderboard/verifier), in its environment
   (`requirements.txt`, plus `requirements-torch.txt`, `-julia.txt` or `-mps.txt` for those
   states), on a card the host's own policy picks:

       VERIFIER=<verifier checkout> maintainer/remeasure.sh <entry folder> <qmbl>/data/<model>/<instance>.json work/<entry> <max hours>

   It clones the code at the stated commit, runs `state.build` if there is one, downloads the
   checkpoint, checks its SHA-256, measures the state twice (`mps-score` for an MPS file) with seeds drawn on the spot and runs `op_verify.py combine`. The instance file
   comes from a current QMBL checkout, so the energy to beat is the live one.

   **Adapter** (2026-12-16). Where the code has no entry point the verifier can call, QMBL may
   write one: a `.py` file in the entry folder named by `state.adapter`, with `state.entry_point`
   in it. `remeasure.sh` copies it into the code checkout after the checkout. Before the
   measurements, check it in the jail with `op_verify.py logpsi-check` against configurations
   whose log psi comes from the submitter's own function, evaluated in float64. The review
   (QMBL RULES.md 8.4) covers the adapter as part of the code that runs.
4. **Decide.** `work/<entry>/entry.json` says `verified: true` only if both measurements qualify
   (every gate passes or warns, the verifier's `DESIGN.md`) and agree within 2.5 sigma, and the energy is
   not below an exact one. A measurement that fails only the burn-in gate (`thermalisation`: the
   sampler had not reached equilibrium) says nothing about the state and is repeated with a new seed;
   `op_verify.py combine` then pairs the two measurements that qualify (2026-12-22). A failed gate on
   the state itself (`kinetic_paths`, `compression`, `continuity` and the others in `physics_gates`), or
   two qualifying measurements that disagree with the submitted energy, is not repeated: the entry does
   not verify. Below a projected or extrapolated energy is allowed, but the entry lists
   those references; a second measurement with a different sampler comes before any public claim:
   `SECOND_TO=work/<entry>/score_<seed>.json maintainer/remeasure.sh ...` runs one measurement with
   the verifier's second sampler and local-energy code (`score --second`, v1.12) and combines it with
   that earlier one; `entry.json` then says `claim_ready: true`.
   The listed energy is the entrant's own, as on every QMBL row (2026-12-11): `publish.mjs` keeps
   QMBL's combined value as `remeasured` and flags the entry when the entrant's value lies more
   than 2.5 combined sigma below it (a value above QMBL's only costs the entrant).
5. **Publish** every entry, verified or not:

       node maintainer/publish.mjs <entry folder> work/<entry>/entry.json <pull request URL>

   writes `results/<model>/<instance>/<entry>.json` and copies the checkpoint, checked against its
   SHA-256, to release `v1` of [checkpoints](https://github.com/quantum-many-body-leaderboard/checkpoints)
   (`links.checkpoint_copy`; needs `gh` with write access there). It copies only under a licence:
   `state.licence`, required from 2026-12-11; for an older entry, read the licence in the code's
   repository and pass `--licence <SPDX id>`. Where the checkpoint host refuses the script's download,
   `--checkpoint-file work/<entry>/<checkpoint>` uses the copy `remeasure.sh` downloaded (same SHA-256
   check). Commit it to the pull request's branch (or
   right after merging), merge, then start the qmbl.org build (`pages` workflow, `workflow_dispatch`
   on quantum-many-body-leaderboard/quantum-many-body-leaderboard), which reads `targets/` and
   `results/` from this repository. The README's leaderboard follows without a hand step: the merge
   changes `results/`, which starts `.github/workflows/readme.yml`. An entry that does not verify is
   listed with the problems from `entry.json` as its flags (2026-10-12): it takes no
   record mark and does not count in its system's score. The problems also go into the review.
   After a second measurement (step 4),

       node maintainer/add_second.mjs <entry folder> work/<entry>/entry.json [--measured YYYY-MM-DD]

   adds it to the result as `second_measurement`, with `claim_ready`; it changes no listing.
6. **Records.** An entry below the target by more than 2 sigma combined is marked as a new record
   on the page. Before saying so anywhere else, re-check the papers citing the instance for a newer
   published energy, as for any record in QMBL.

## Draft finite deterministic format: execution disabled

RULES.md §8.3 permits finite-subspace deterministic variational energies. The metadata schema
now recognizes a constrained recipe for format review only. **Do not run or accept this recipe**:
`remeasure.sh`, `publish.mjs`, and `add_second.mjs` reject it, including the `publish none`
spot-check option, and validation rejects result files referring to these entries. All three legacy paths admit only the seven supported legacy frameworks; missing or unknown framework (including absent submission metadata) fails closed. No shell
command or arbitrary build field is admitted by this format. A separate maintainer-approved,
credential-free, no-network isolated evaluator with pinned inputs/runtime, resource limits,
reference-free Hamiltonian input, exact precision checks and trusted verification receipts must
be implemented and tested before changing these guards. Existing sampled/MPS handling is unchanged.
