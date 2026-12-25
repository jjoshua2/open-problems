#!/bin/bash
# Set HEG_REFIT=1 on a clean worktree to repeat every fit instead of testing archived models.
set -euo pipefail
source grid/env.sh
export HEG_REPLAY=1
for stage in build initial frozen audit fast mala verify start audit64 A controls B C T U analysis torus mixture first rest bounded recheck extra long order digest physics extended shrink repeat direct cap integrity checkrefits chaincheck evaluate tailcost; do
    date -u
    bash grid/replay.sh "$stage"
done
