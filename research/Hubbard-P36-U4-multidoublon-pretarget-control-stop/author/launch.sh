#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
grep -Fq APPROVED REVIEW-AUTHORIZATION.txt
grep -Fq "$(sha256sum PRELOCK.sha256 | cut -d' ' -f1)" REVIEW-AUTHORIZATION.txt
sha256sum -c PRELOCK.sha256
test ! -e RESULT.json
start=$(cat START_EPOCH.txt); now=$(date +%s); remaining=$((start+120-now-4)); test "$remaining" -gt 0
echo "start=$start now=$now remaining=$remaining hard=$((start+120))" > LAUNCH.log
set +e
taskset -c 2 timeout --kill-after=1s "${remaining}s" prlimit --as=134217728 --cpu="$remaining" --fsize=15728640 -- python3 -B author.py target > TARGET.log 2>TARGET.stderr
rc=$?
set -e
echo "$rc" > TARGET.exit
exit "$rc"
