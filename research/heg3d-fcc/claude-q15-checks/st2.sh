#!/bin/bash
# one line per finished run, progress of running ones
cd /home/claude/q15; date -u +%T
/home/claude/vver/bin/python - <<'P'
import json,glob,os,re,numpy as np
for f in sorted(glob.glob('runs/v_1[37]*_s[12].json')):
    r=json.load(open(f)); g=r['gates']+r['physics_gates']; print(os.path.basename(f)[2:-5],f"{r['energy_per_site']*1e6:.2f} +- {r['sigma_per_site']*1e6:.2f} {'qualified' if r['qualified'] else 'NOT qualified'} margin {r['margin_per_site']*1e6:.1f}",'notpass:',[(x['name'],x.get('status') or 'fail',re.sub(r'.*= ','',x['detail'])[:12] if x['name']=='rhat' else '') for x in g if x.get('status',('pass' if x.get('pass') else 'fail'))!='pass'],'wall',round(r['wall_s']))
P
for f in runs/v_1[37]*_s?.log; do j=${f%.log}.json; [ -f $j ] || echo "$(basename $f .log): $(tail -n1 $f | cut -c1-70) $(/home/claude/vver/bin/python -c "import numpy as np;z=np.load('$j.ck.npz');print('moves',int(z['done']),'blocks',int(z['nb']),'/16')" 2>/dev/null)"; done; uptime | sed 's/.*load/load/'
