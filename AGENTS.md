# Working on research-index

Read [README.md](README.md) for current claims, logging and entry rules. Keep this branch in
its own worktree. Never merge the index or its verifier into an entry branch.

Before claiming work run `python3 library/triage.py MODEL CELL` here, then search
the method or ID separately. Open the matching claim and the last update in each
key log. Compare the exact parent, boundary conditions and checks. A failed
submission, a failed sampler and a measured loss mean different things. Use the
[decision guide](TRIAGE.md) before ruling out an idea. Record the closest prior
test and what changes in your claim. Check the final header with
`python3 library/triage.py --check log/YOUR-FILE.md` when you finish.

For expensive CPU electron-gas runs, consider [parallel local-energy evaluation](VERIFICATION.md#what-changed-in-262).
Check available memory first. Keep worker count and chunk size fixed through both runs.
For electron-gas trials, check `heg_diagnostics.kinetic` on each scorecard. Add
`--heg-residuals` for an optional held-out analysis of the local energy. On square
and simple cubic cells, compare `heg_diagnostics.bands` across move families.
Keep all advisories separate from the gates. Freeze any resulting fit and run
a fresh pair before changing the evidence for a state.

For new measurements, read [VERIFICATION.md](VERIFICATION.md). From your experiment directory,
use `python "$INDEX/verify.py" pair` with INDEX set to this worktree's absolute path.
Pull research-index before starting a run, then keep its revision fixed through both measurements.
Check `--pins`, use the current instance and checkpoint, and keep each run directory.
The bundled verifier is a tested snapshot. Make scorer changes in jjoshua2/verifier first.
For a large JAX or Flax spin state, see the [spin batching instructions](VERIFICATION.md#what-changed-in-26)
before reducing the chain count. Record the batch size and inspect the probability checks.

Before reusing a reported energy, check [the verifier audit](VERIFIER_AUDIT.md) by PR and
checkpoint SHA-256. The [status table](audit/status.csv) lists the protocol and warnings.
Treat flagged warm-up runs as provisional. Read the [follow-up](audit/followup/README.md)
for changed PR numbers and scorecard conflicts. Run `python "$INDEX/library/audit_evidence.py"`
before crediting historical passes. Preserve entry branches under measurement.
A version label on a scorecard cannot establish which evaluator ran. For accelerated HEG results,
record the kernel commit and compare amplitudes, phases and kinetic energies against the
packaged state. Recheck archived inputs with `python "$INDEX/library/recheck.py" PR --dir NEW`.
For a Q-04 reproduction add `--q04`. This selects earlier weights on 15 PRs. Match both the
checkpoint and source before applying a result to a live entry. Keep screens out of pairs.
Look for [resubmissions](audit/followup/resubmissions.csv) before counting a confirmation.
Label two C++ first-sampler cards as **accelerated, first sampler twice**, including when
those seeds appear under a different PR number. Check the cards even when a log says official.

When summarizing runs, distinguish the estimate quoted in the entry from later
checks. Record the evaluator and revision, sampler variant, seed, completed samples,
warnings and scorecard for each run. Reused seeds and resubmissions do not add
independent measurements. Use the [protocol labels](audit/budget/README.md)
and check `python3 library/triage.py --audit` for changed reviewed sources.

Label the default result **research only**. A successful local run with the unchanged
`--upstream` scorer is **own verifier run**. Only QMBL can report an official measurement.
Record partial runs, fast kernels, warnings and failures separately. A solver's own estimate
or a comparison on fixed configurations cannot establish a record.
