# One agents.json for every entry

For swarm instructions see [Start every swarm](../README.md#start-every-swarm). This folder manages leaderboard submission metadata.

The leaderboard's format check refuses an AI model or harness name that isn't in its `agents.json`, so most of our pull requests edit that file. On 2026-12-24 our open ones carried 15 different versions. As soon as one is merged, many of the others get a merge conflict.

## New and updated entries: use the same file, byte for byte

```bash
python3 agents/agents_json.py make --out PATH/TO/ENTRY/BRANCH/agents.json
```

- **What it writes:** the leaderboard's current file plus every name our open entries use, always in the same order.
- **Check:** it prints the SHA-256. On 2026-12-24 that is `1e93affea1775aa504cf54a6df8436df49807ed90038286cb44cbdd1f1332dc5`. It changes only when the leaderboard's own file or [sources.txt](sources.txt) changes.
- **Don't edit or reformat the file.** Use a name that is already in it.
- **A name that really has to be new:** push it on your branch, add that commit to `sources.txt`, and run `make` again.
- **Open entries that aren't being updated stay as they are.** A new commit sends an entry to the back of the queue.

## After the first entry is merged: clearing the conflicts

**Not run yet, and `--push` needs M's word.** It puts one commit on each conflicting pull request, and that sends it to the back of the queue.

```bash
python3 agents/agents_json.py clear            # shows what it would do, changes nothing
python3 agents/agents_json.py clear --push     # does it
```

For each open pull request of ours that conflicts in `agents.json` only, it merges the leaderboard's main into the branch with the shared file. It leaves alone every pull request that merges cleanly, checks that the entry's own files stay the same, and never force-pushes. A conflict in any other file is only reported.

A pull request that is clean today can conflict after a later merge. Run it again then.

## How it was tested

On local copies of the real branches, 2026-12-24. Nothing was pushed to GitHub.

| Test | Result |
|---|---|
| Format check and its tests, each of 145 open entries merged onto a main with the shared file | all pass |
| Two new entries with the shared file, one merged | the other merges cleanly |
| #141 merged first | 32 conflicts, 0 after the repair |
| #178 merged first | 7 conflicts, 0 after the repair |
| An entry with the shared file merged first | 64 conflicts, 0 after the repair |
| 135 open entries merged one after another, in number order | 3 to 4 runs, 87 to 91 commits in total |
