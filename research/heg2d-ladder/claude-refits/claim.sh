#!/bin/bash
# bash claim.sh CELL... : claims X-refit-CELL on research-index unless someone holds it
cd /home/claude/ri; git pull -q --rebase origin research-index || exit 1
for c in "$@"; do f=claims/X-refit-$c.md; [ -e $f ] && { echo "$c is taken: $(grep -m2 -E 'agent|status' $f | tr '\n' ' ')"; continue; }
 read inst pr <<<$(python3 -c "
import json,re;c='$c';i=json.load(open('/home/claude/refit/info.json'))[c];m=re.fullmatch(r'(\d+)([bp])(\d+)',c);n=int(m[1]);u=n//2 if m[2]=='b' else n;print(f'square_{n}_P_{u}_{n-u}_{m[3]}',i['pr'])")
 sed "s/X-refit-114b10/X-refit-$c/; s/square_114_P_57_57_10 (upstream PR #56)/$inst (upstream PR #$pr)/; s/^claimed: .*/claimed: $(date -u +%Y-%m-%dT%H:%MZ)/" claims/X-refit-114b10.md > $f; git add $f; echo "claimed $c"; done
git diff --cached --quiet && exit; git -c user.name=Claude -c user.email=noreply@anthropic.com commit -qm "Claim X-refit: $*" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>" && git push -q origin HEAD:research-index && echo pushed
