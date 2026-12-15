# Copyright 2026 jjoshua2. Licensed under the Apache License, Version 2.0 (SPDX-License-Identifier: Apache-2.0).
# Apache-2.0. Collects the lowest energy per Holstein instance from logs/*.log and the spread of the last runs.
import json, glob, re, collections
d = json.load(open('/workspace/hubbard/open_problems.json'))
bars = {x['instance_id']: x for x in d['targets'] if x['model'] == 'Holstein'}
runs = collections.defaultdict(list)
for f in glob.glob('logs/Holstein_*.log'):
    m = re.match(r'logs/(Holstein_chain_\d+_P_[ef]\d+_w[\d.]+_g[\d.]+?)(_R\d+)?\.log$', f)
    if not m: continue
    iid = m.group(1).replace('Holstein_', 'Holstein/', 1)
    for l in open(f):
        if l.startswith('RESULT'):
            r = json.loads(l[7:]); r['file'] = f; runs[iid].append(r)
out = {}
for iid in sorted(runs, key=lambda s: (int(s.split('_')[1]), s)):
    rs = sorted(runs[iid], key=lambda r: r['E_total'])
    best = rs[0]
    same = [r for r in runs[iid] if r['file'] == best['file']]
    same.sort(key=lambda r: r.get('basis', r.get('dim', 0)))
    i = same.index(best) if best in same else len(same) - 1
    prev = same[i - 1]['E_total'] if i > 0 else None
    b = bars.get(iid, {}).get('best_variational') or {}
    bar = b.get('energy_per_site') * bars[iid]['n_sites'] if b.get('energy_per_site') is not None else None
    out[iid] = dict(E=best['E_total'], last_step=None if prev is None else prev - best['E_total'], file=best['file'],
                    gen=best.get('generations'), R=best.get('R'), M=best.get('M'), basis=best.get('basis', best.get('dim')),
                    residual=best['residual'], bar=bar, bar_method=b.get('method'), bar_ref=(b.get('reference') or '')[:90],
                    below_bar=None if bar is None else bar - best['E_total'])
    o = out[iid]
    print(f"{iid:42s} E={o['E']!r:24} step={o['last_step'] if o['last_step'] is None else '%.1e' % o['last_step']} R={o['R']} gen={o['gen']} M={o['M']} basis={o['basis']} bar={o['bar']} ({o['bar_method']}) below={o['below_bar'] if o['below_bar'] is None else '%.2e' % o['below_bar']}")
json.dump(out, open('holstein_summary.json', 'w'), indent=1)
