#!/bin/sh
# Use --check during a run. Other modes update a dedicated index between assignments.
# Keep stdout clean for coordinators using --json.
set -eu
(
    cd "$(dirname "$0")"
    case "$*" in
        ""|--json) ;;
        --check)
            # Read the remote tree without merging, moving HEAD or touching active input files.
            git fetch --no-tags origin refs/heads/research-index
            tip=$(git rev-parse FETCH_HEAD)
            printf 'local %s\nlatest %s\n' "$(git rev-parse HEAD)" "$tip"
            changed=$(git diff --name-only HEAD "$tip" -- AGENTS.md CLAUDE.md SWARM.md \
                VERIFICATION.md TRIAGE.md start.sh verify.py verifier/REVISION verifier/MANIFEST.json \
                library/triage.py claims/TEMPLATE.md log/TEMPLATE.md)
            if [ -n "$changed" ]; then
                printf 'Changed instructions or verifier files\n%s\n' "$changed"
                echo "Keep active pairs frozen. Refresh separately or between assignments."
            else
                echo "No tracked policy or verifier changes. Refresh claims before the next item."
            fi
            exit 0 ;;
        *) echo "usage: sh start.sh [--json | --check]" >&2; exit 2 ;;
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
