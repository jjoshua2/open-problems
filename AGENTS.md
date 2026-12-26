# Working on research-index

Read [README.md](README.md) for current claims, logging and entry rules. Keep this branch in
its own worktree. Never merge the index or its verifier into an entry branch.

For new measurements, read [VERIFICATION.md](VERIFICATION.md). From your experiment directory,
use `python "$INDEX/verify.py" pair` with INDEX set to this worktree's absolute path.
Pull research-index before starting a run, then keep its revision fixed through both measurements.
Check `--pins`, use the current instance and checkpoint, and keep each run directory.
The bundled verifier is a tested snapshot. Make scorer changes in jjoshua2/verifier first.

Label the default result **research only**. A successful local run with the unchanged
`--upstream` scorer is **own verifier run**. Only QMBL can report an official measurement.
Record partial runs, fast kernels, warnings and failures separately. A solver's own estimate
or a comparison on fixed configurations cannot establish a record.
