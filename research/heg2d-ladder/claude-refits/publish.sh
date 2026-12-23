#!/bin/bash
# bash publish.sh CELL EXPECTED_HEAD : after M's yes, replaces the entry folder on the pull request's branch with a normal commit
set -e; c=$1; cd /home/claude/open-problems; read b old <<<$(python3 -c "import json;i=json.load(open('/home/claude/refit/info.json'))['$c'];print(i['branch'],i['folder'])"); E=/mnt/project-files/heg2d-refits/$c/entry/submissions/HEG2D; inst=$(ls $E); new=$(ls $E/$inst)
git fetch -q --depth 5 origin +refs/heads/$b:refs/remotes/origin/$b; [ "$(git rev-parse origin/$b)" = "$2" ] || { echo "head moved, stopping"; exit 1; }
W=/home/claude/pub-$c; git worktree add -q --detach $W origin/$b; cd $W; [ -d submissions/HEG2D/$inst/$old ]; git rm -rq submissions/HEG2D/$inst/$old; mkdir -p submissions/HEG2D/$inst; cp -r $E/$inst/$new submissions/HEG2D/$inst/; git add submissions/HEG2D/$inst; git status --short
git -c user.name=Claude -c user.email=noreply@anthropic.com commit -qm "HEG2D/$inst: refitted state, lower energy" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"; [ "$(git ls-remote origin refs/heads/$b | cut -f1)" = "$2" ]; git push -q origin HEAD:refs/heads/$b; echo "$c pushed $(git rev-parse HEAD)"
