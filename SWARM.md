# Start or steer a physics agent

Copy one prompt into a new or existing session. Append the assignment, hardware and time limit if you have them. These prompts all use the [current policy](https://github.com/jjoshua2/open-problems/blob/research-index/AGENTS.md). For a shell, use [one checkout per worker](README.md#working-on-something). For a chat with GitHub access only, use the branch and commit when fetching files.

For a running worker with the old launcher, use a separate checkout or the GitHub branch view for the first check. Keep a private checkout for each active pair until it finishes. See the [December 29 review and targeted prompts](audit/swarm/README.md).

## New cloud worker

```text
Work on QMBL physics in jjoshua2/open-problems. Read AGENTS.md at the latest research-index commit, even if you start on another branch. Use README.md → Working on something to create your own index checkout and run sh "$INDEX/start.sh". If you only have GitHub access, read the same files at that commit and tell me which actions are unavailable.

Follow my assignment first. If none is specified, pick one unclaimed, affordable test that could change a decision. Check the exact instance, aliases, method, closest win and miss, open claims and latest log updates. Tell me the index commit, verifier pin, claim path, control, change, success threshold and stop budget. Continue within scope once your claim lands and you recheck overlaps. Use the live verification and logging rules. Return the log link, measured effect or blocker, evidence level and next decisive test.

Check for policy and pin changes before expensive work and about every two hours while active with sh "$INDEX/start.sh" --check or the latest branch on GitHub. Refresh between jobs. Keep running pairs frozen.
```

## Ongoing cloud worker

Use for Claude, Codex, Grok Bot, Muse, Duet or any existing session.

```text
Continue your current QMBL assignment. Keep your claim, branch, budget and all partial results. Read https://github.com/jjoshua2/open-problems/blob/research-index/AGENTS.md at the latest commit in a separate checkout or through GitHub. Keep any running pair on its original scorer, inputs, seeds and plan. Do not restart it to adopt new instructions.

At the next safe checkpoint, give me the claim, actual run revision and pin, checks completed, blockers and stop condition. Preserve old provenance and mark missing information unknown. Finish and log this item, including partial attempts. Before another row, refresh the index, run start.sh, check for overlap and follow the new rules. Stay within the original assignment.

Check for policy and pin changes before expensive work and about every two hours while active with sh "$INDEX/start.sh" --check or the latest branch on GitHub. Refresh between jobs. Keep running pairs frozen.
```

## Local Codex or Devin on WSL

```text
Continue the QMBL work already running on WSL. Locate your experiment and index checkouts, check their remotes, branches and local changes, and identify active runs before touching anything. Preserve all processes, uncommitted work and frozen verifier inputs. Never pull in a checkout serving a live run.

Read AGENTS.md from the current research-index branch of jjoshua2/open-problems. Use its README setup in a separate shell with a private index checkout per worker. Run sh "$INDEX/start.sh" there and report your index path, commit, current claim, actual verifier pin and next checkpoint. Reconcile overlapping work before spending more compute. Keep the current job on its old pin through completion. Apply the new rules at the next safe boundary, log the results and link the handoff.

Check for policy and pin changes before expensive work and about every two hours while active with sh "$INDEX/start.sh" --check or the latest branch on GitHub. Refresh between jobs. Keep running pairs frozen.
```

## Dot or coordinating chat

```text
Coordinate my QMBL physics work using jjoshua2/open-problems at the current research-index tip. Read AGENTS.md, claims/README.md, active claims and the newest related logs. Check the reported index commit and actual verifier pin separately for each worker. Flag unknowns, overlapping instance and method combinations, stale claims, missing controls and results that still need verification. Keep active pairs frozen.

Give me a short list of who owns what, what to continue or hold, and one next test per available worker. Prepare a separate paste-ready steer for each worker that needs one. Do not assume you can see a live process from a claim. Distinguish observed activity from what needs confirmation. Do not launch jobs or change other workers' claims without my direction.

Check for policy and pin changes before expensive work and about every two hours while active with sh "$INDEX/start.sh" --check or the latest branch on GitHub. Refresh between jobs. Keep running pairs frozen.
```

## Check adoption

For new work, look for `index_commit` in the [claim](claims/TEMPLATE.md) and matching [log](log/TEMPLATE.md). Different commits can contain identical policy. Compare the files before calling a worker out of date. The run's `evaluator` records what measured it. A worker that only read a link has not demonstrated a verifier run.

From a clean, refreshed checkout, compare against the index SHA saved at your previous dispatch. If the clone is shallow, fetch that full SHA first with `git fetch --no-tags origin "$PREVIOUS_INDEX_COMMIT"`.

```sh
python3 library/audit_swarm.py "$PREVIOUS_INDEX_COMMIT"
python3 library/audit_swarm.py "$PREVIOUS_INDEX_COMMIT" --json
```

Check `qdot_mentions` separately against [quantum-dot coverage](audit/qdot/coverage.csv). These research rows retain their upstream stage. Check upper and lower tables too.

Read the flagged files. An edit may be a retrospective correction. The audit checks headers, claim links and literal mentions of untouched IDs in potentially open claims. Some mentions exclude a row. Check aliases, scope, current activity and raw evidence by hand. Only the owner should change a claim. Do not dispatch a blind test or disclose other results to a blinded worker.
