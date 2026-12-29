#!/bin/sh
# Run only between assignments, in a dedicated research-index checkout.
# Keep stdout clean for coordinators using --json.
set -eu
(
    cd "$(dirname "$0")"
    case "$*" in
        ""|--json) ;;
        *) echo "usage: sh start.sh [--json]" >&2; exit 2 ;;
    esac
    if [ "$(git branch --show-current)" != research-index ] ||
       ! git diff --quiet || ! git diff --cached --quiet; then
        echo "Use a clean research-index checkout. Keep local edits and active runs separate." >&2
        exit 1
    fi
    git fetch --no-tags origin refs/heads/research-index
    tip=$(git rev-parse FETCH_HEAD)
    if ! git merge-base --is-ancestor HEAD "$tip"; then
        echo "Local commits or missing history. Reconcile separately before starting work." >&2
        exit 1
    fi
    git merge --ff-only "$tip" >&2
    exec python3 -B library/triage.py --brief "$@"
)
