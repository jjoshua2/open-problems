#!/bin/bash
# Run before each piece of work: fetch everything, move the index worktree to the latest commit, show what is new.
MAIN=/home/josh/projects/open-problems; IDX=/tmp/ri-devin; VER=/tmp/vblocks; MARK=/tmp/.ri-last-seen
date
timeout 200 git -C $MAIN fetch -q origin 2>&1 | tail -2; echo "fork fetch rc=$?"
timeout 100 git -C $MAIN fetch -q upstream main 2>&1 | tail -2
timeout 60 git -C $VER fetch -q origin main 2>&1 | tail -2; timeout 60 git -C $VER fetch -q jjoshua2 2>&1 | tail -2
old=$(cat $MARK 2>/dev/null || git -C $IDX rev-parse HEAD)
if [ -z "$(git -C $IDX status --porcelain)" ]; then git -C $IDX checkout -q --detach origin/research-index; else echo "INDEX HAS LOCAL CHANGES, not moved:"; git -C $IDX status --short; fi
new=$(git -C $IDX rev-parse origin/research-index); echo "index $old -> $new: $(git -C $IDX rev-list --count $old..$new) new commits"
git -C $IDX diff --name-status $old $new -- claims log library | head -60
echo $new > $MARK
echo "verifier: behind origin/main by $(git -C $VER rev-list --count HEAD..origin/main)"; git -C $VER log --oneline HEAD..origin/main | head
echo "newest fork branches:"; git -C $MAIN for-each-ref --sort=-committerdate --format='%(committerdate:relative) %(refname:short)' refs/remotes/origin | head -15
