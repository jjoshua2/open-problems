#!/bin/bash
# kc.sh CELL NU:ND P rs... : kernel check of several rows, P at a time, one clean output file per row
cd /home/claude/q15; c=$1 u=$2 p=$3; shift 3; printf '%s\n' "$@" | xargs -P$p -I{} sh -c "timeout 1800 ../vver/bin/python kcheck2.py $c $u {} revrev > runs/kc_${c}_{}.txt 2>&1"
for r in "$@"; do ../vver/bin/python - $c $r <<'P'
import sys,re,json
c,r=sys.argv[1:]; t=open(f'runs/kc_{c}_{r}.txt').read(); a=[float(x) for x in re.search(r'logpsi rel diff (\S+) sampler value (\S+)',t).groups()]; e=re.search(r'revrev.*?E: ?E? ?(\S+) lap|revrev.*?: E (\S+) lap',t); e=e[1] or e[2]; d=float(re.search(r'moves (\S+)',t.split('drift after')[1])[1]); assert max(a)<1e-12 and float(e)<1e-2 and d<1e-8,(c,r,t)
j=json.load(open('runs/kcheck.json')); j[f'{c}_{r}']=[f'{max(a):.1e}',e]; json.dump(j,open('runs/kcheck.json','w')); print(c,r,j[f'{c}_{r}'],'drift',d)
P
done
