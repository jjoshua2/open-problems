# SPDX-License-Identifier: Apache-2.0
"""Render the per-attempt ledger from the compact JSON receipts, without banks."""
import json
from pathlib import Path
from math import isfinite
from hashlib import sha256

ROOT=Path(__file__).resolve().parent
DATA=ROOT/'data'

def row(*items):
    return '| '+' | '.join(str(k) for k in items)+' |'

def table(rows,labels):
    rows.append(row(*labels))
    rows.append(row(*['---']*len(labels)))

def link(key):
    return f'[{key}](data/{key}.json)'

def pi(z):
    return ' ± '.join(f'{x:.3f}' for x in z)

def read(name):
    return json.loads((DATA/(name+'.json')).read_bytes())

def render():
    files=sorted(DATA.glob('*.json'))
    allcards={p.stem:json.loads(p.read_bytes()) for p in files}
    jobs={k:c for k,c in allcards.items() if 'cfg' in c and 'bank' in c and 'stats' in c}
    text=['# Measurement ledger for the 21-electron square','',
          'Each energy and difference uses µHa per electron. All entries below are local. '
          'Keep the warnings in the linked cards, including any failed numerical check. '
          'The [full verifier pairs](README.md) have their own gate results.','',
          '## Fresh native trajectories','',
          'D is ordinary sampling, G uses the squared-gradient guide with inverse weights. '
          'HMC with six jittered leapfrog steps and a plain proposal uses uniform and perturbed grid starts. '
          'Crowd runs instead use four start types and Metropolis sweeps. Crowd and stress rows are diagnostics only. '
          'Burn and retained counts are per chain. The balance is kinetic minus gradient form. '
          'Its direct-law variance can diverge at nodes. Use the guide to judge significance. '
          'Tau is the energy influence autocorrelation time. ESS fraction and maximum relative weight refer to importance weights, '
          'independent of the time correction. The linked rows include time and start splits, variance, blocked errors and chain sums.','']
    table(text,['Direct card','Law','Seed','Chains','Burn','Kept','E ± SE','Balance ± SE','Tau','ESS fraction','Max weight','Time s','Flags'])
    seeds=set()
    ids=set()
    count=0
    for name,c in sorted(jobs.items(),key=lambda p:p[1]['cfg']['seed']):
        a=c['cfg']
        assert a['seed'] not in seeds
        seeds.add(a['seed'])
        assert not ids.intersection(c['motion']['chainIDs'])
        ids.update(c['motion']['chainIDs'])
        assert a['chains']==c['chains'] and a['count']==c['count']
        e=c['stats']['E']
        b=c['stats']['B']
        w=c['weights']['E']
        flags=', '.join(map(str,c['flags'])) or '—'
        text.append(row(link(name),'G' if a['guide'] else 'D',a['seed'],c['chains'],a['burn'],
                    a['count'],pi(e['value']),pi(b['value']),round(e['tau'],2),round(w['ESS'],4),
                    round(w['maxRelative'],3),round(c['seconds'],1),flags))
        count+=c['count']*c['chains']
    text.extend(['',f'{len(jobs)} banks, {len(ids):,} chains, {count:,} retained configurations including diagnostics. '
                 'The comparisons below reuse them.','', '## Signed bridge tests','',
                 'A positive difference favors the second state. The raw bridge column precedes subtraction of the signed Hermitian cross term. '
                 'SEs delete entire chains with normalization refitted. Start and time columns are differences of signed estimates. '
                 'This table gives no independent repetitions for analyses of the same draws.',''])
    table(text,['Bridge card','A','B','Raw bridge ± SE','Signed ± SE','Max block SE','Start split','Time split','Seconds'])
    for k,c in allcards.items():
        if not (k.endswith('angle') and 'sources' in c):
            continue
        sources=c['sources']
        assert [jobs[n]['bank'] for n in sources]==c['banks']
        s=c['stats']['signedGain']
        text.append(row(link(k),*sources,pi(c['stats']['gain']['value']),pi(s['value']),
                        round(s['maxBlockSE'],4),pi(s['start']),pi(s['time']),round(c['seconds'],1)))
    text.extend(['','## Optimizations and fixed inputs','',
                 'Each Newton fit completed 60 updates with 2,048 walkers. No rows in this section estimate a final energy. '
                 'The angular fit uses [its own archive](angular.md). '
                 'The first finite-difference screen required gradient error below .0001 and kinetic error below .05. '
                 'The next two columns give maximum kinetic discrepancies on 19 pilot points against packaged log-Hessian AD '
                 'and a separate signed or shifted contraction. Their target was below .0001. '
                 'The independent build stress test includes 48 off-law inputs and 16 direct samples. '
                 'See [verification](verification.md) and [derivatives](pole.md).',''])
    table(text,['State','Fit','Seed','Native FD','Log Hessian','Signed AD','Shifted AD','Build stress'])
    for k in allcards:
        if not k.endswith('check') or 'stencils' not in allcards[k]:
            continue
        key=k[:-5]
        f=key+'train' if key!='rounds' else 'optimization'
        d=allcards.get(f)
        seed=(d['args']['seed'] if key=='rounds' else d['args'][-1]) if d else '—'
        last=allcards[k]['stencils'][-1]
        fd=max(map(abs,last['Terror']))
        passed=fd<.05 and max(last['gradMax'])<.0001
        cells=[]
        for tag in ('jax','signed','pole','build'):
            s=key+tag
            if s not in allcards:
                cells.append('—')
                continue
            r=allcards[s]
            if tag=='pole':
                z=r['summary']['kineticError']
            elif tag=='build':
                z=r['main']['summary']['maxKinetic']
            else:
                z=r['dT']
            assert isfinite(z)
            cells.append(f'[{z:.3g}](data/{s}.json)')
        text.append(row(key,link(f) if d else '—',seed,
                     f'[{"pass" if passed else "miss"} {fd:.3g}](data/{k}.json)',*cells))
    raw='\n'.join(text)+'\n'
    path=ROOT/'measurements.md'
    if path.exists():
        assert path.read_text()==raw
    else:
        path.write_text(raw)
    print(len(jobs),count,len(ids),sha256(raw.encode()).hexdigest())

if __name__=='__main__':
    assert __debug__
    render()
