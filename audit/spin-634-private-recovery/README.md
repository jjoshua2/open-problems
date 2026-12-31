# Square 196, J2 = 0.6, submission #634

**December 31** · [Interruption report](../../log/2026-12-31-X-spin-634-private-recovery-Codex.md) · [Original plan](plan.json) · [Last confirmed save](warm-1348.json)

The December 30 archive contains public summaries through sweep 1,348. It cannot restore the chains.
The original private host is unavailable here. If it comes back, inspect the original directory,
processes, lock, logs, checkpoint and verdict first. Only the original job may use that plan
and restart file. Follow its [recovery procedure](../../claims/X-spin-634-private-recovery.md).
Do not rebuild its binary, change the machine check or reopen a verdict.

## Preparing a separate attempt

Use a long-lived Linux host with a persistent **private** filesystem for both the environment and
working directory. Pick a location that survives closing the session, outside any shared checkout.
The preparation utility cannot tell whether your host will retain a volume. A temporary worker
with a second scratch directory has already lost this job twice. The verifier checks processor,
core count, dependencies and absolute paths. Copies on other machines may be unusable.

From a clean dedicated research-index clone, run the launch checks in [AGENTS.md](../../AGENTS.md).
Rule out an active attempt or result and reserve any new pair before starting one. Install the
[pinned research dependencies](../../VERIFICATION.md#setup) in a persistent environment with
Python, NumPy, GNU C++ and OpenMP. Use that interpreter to stage the files.

```bash
umask 077
git fetch --no-tags --depth=1 origin f6b0b5d874c2d1c7f3eb075d57172647de68944b
python audit/spin-634-private-recovery/prepare.py "$PRIVATE_RUN"
```

Set `PRIVATE_RUN` to an absolute, **new** directory whose parent exists. Preparation copies
committed files from the [signed source](https://github.com/jjoshua2/open-problems/tree/f6b0b5d874c2d1c7f3eb075d57172647de68944b/research/x-j1j2-sq196-frust/transfer)
and this checkout's committed verifier. It rebuilds the library locally, checks the instance,
reference, guide and generated parameter hashes, checks both evaluation orders, and runs an
isolated log-amplitude check. It stages no prior score or checkpoint. Inspect `pins.log`,
`preflight.log`, `logpsi.log`, `entry.sha256`, `index_commit`, `verifier_commit` and `run.sh`.
A failed stage leaves evidence and no launch script. Keep the environment and files fixed.

## Launch and continuation on that host

From a persistent terminal or job manager, after reservation and successful preflight, run

```bash
cd "$PRIVATE_RUN"
umask 077
bash run.sh >> runner.log 2>&1
```

One sequential pair, seeds 3324911349 and 3577431295, six OpenMP threads, one BLAS thread,
90 hours per score. Preserve both 65,536-draw budgets, guide, corrected hybrid first sampler,
independent second sampler, trace, compact energies and host deduplication. Record the actual
protocol in both cards, including spacing if the pin has changed. Inspect the plan and the first
valid save before leaving this job unattended. From the run directory use the staged environment
to run `python read_progress.py first` or `python read_progress.py second` while that sampler is active.
Only publish the summary. Keep raw chains, traces and restarts private.

After an interruption check the original process, lock, logs and any verdict. Only repeat the
same command on the same host for a confirmed technical interruption with matching files.
The launcher refuses a missing first save after launch or a missing second save once its log
exists. Stop and investigate such a refusal. The pair runner separately checks for a completed
or failed verdict. Never delete a marker, change a seed or combine work from separate attempts.

## Preparation check

The [December 31 preflight](stage-check.json) used 986670bb and no sampling. The generated runner
also refused a lost first checkpoint, lost second checkpoint and changed parameter file on throwaway
copies. This tests staging and validation. It says nothing about long-run host persistence or mixing.
