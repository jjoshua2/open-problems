# SPDX-License-Identifier: Apache-2.0
"""Chain and batch tables from archived cards, with each warning left visible."""
from argparse import ArgumentParser
from itertools import product
import numpy as np
from check import OUT,read,key,sha

def pair(y,n=3):
    return f'{y[0]:.{n}f} ± {y[1]:.{n}f}'.replace('-','−')
def names(a):
    return ', '.join(dict.fromkeys(k+' '+s for k,s,*_ in a['flags'])) or 'none'
def table(h,rows):
    return ['| '+' | '.join(str(x) for x in row)+' |' for row in [h,['---']*len(h),*rows]]+['']
def attempts(n):
    for j in range(1,n+1):
        for phase,test,t in product('GC',(1,0),range(2)):
            k=key(phase,t)+('test' if test else '')
            link=f'batch{j}/{k}.json'
            rec=read(OUT/link)
            c=rec['cfg']
            label=f'{j} {phase}{10+t}'+(' check' if test else '')
            yield j,label,link,c,rec
def ledger(n):
    output=[]
    def intro(s): output.extend([s,''])
    intro('# All matched 128 measurements')
    intro('Use [the predeclared tests](plan.md) and [compact result](three.json). All estimates are µHa/e unless dimensionless. S means the shared trial. L means the frozen local update. Each card has eight chains. Check runs contribute no production draws. Shift is the independent translation seed. Warnings on short checks are retained.')
    attempts_table=[]
    effort=[]
    batch=[]
    for j,l,path,c,r in attempts(n):
        h=r['stats']
        test=c['smoke']
        tag=f'[{l}]({path})'
        m=c['count']*8
        e='excluded' if test else pair(h['E']['value'])
        u='—' if test else pair(h['gainPrice']['value'],4)
        attempts_table.append([tag,c['seed'],c['shift'] or '—',c['burn'],f'{m}/{m}',e,u,names(r),round(r['seconds'],1)])
        if test:
            continue
        a=h['E']
        w=r['weights']['E']
        z=read(OUT/path.replace('.json','blocks.json'))
        assert r['bank']==z['bank']
        tau=a['tau']
        influence=max(v['squareShare'] for v in r['influence'].values())
        effort.append([tag,round(a['influenceVariance'],1),round(tau,2),round(m/tau/r['seconds'],2),
                       round(w['ESS'],4),round(w['sign'],5),round(w['maxRelative']/m,6),
                       round(influence,4),round(max(z['rhat']),5),max(r['motion']['longestHolds'])])
        batch.append([tag,pair(a['time']),pair(a['start']),pair(h['B']['value'],2),pair(h['B']['time'],2),
                      pair(h['gain']['value'],4),pair(h['gainPrice']['time'],4),pair(h['gainPrice']['start'],4)])
    output+=table(['Batch / trial','Seed','Shift','Burn','Requested / retained','E','L − S by price','Flags','s'],attempts_table)
    intro('## Production diagnostics')
    intro('Energy influence variance in (µHa/e)², autocorrelation time in cycles. ESS/s uses the entire card wall time. The fraction is the signed weight ESS divided by count, before time dependence. The largest absolute normalized weight and maximum single-point share of squared influence refer to different quantities. Share uses the four monitored tests E, B, raw and price. The R-hat column takes the maximum over signed influences. See cards for the original amplitude-ratio, weight, energy and Bragg checks.')
    output+=table(['Job','Var','Time','ESS/s','Fraction','Sign','Max weight','Share','R-hat','Longest hold'],effort)
    intro('## Paired results and split checks')
    intro('Time means early minus late and start means uniform minus ordered. Raw and price gains share each path. Retain all chains.')
    output+=table(['Job','E time','E start','Balance','Balance time','Raw L − S','Price time','Price start'],batch)
    intro('## Launches')
    for j in range(1,n+1):
        row=read(OUT/f'batch{j}/receipt.json')
        times=row['timing']
        hours=sum(float(x.split()[-1]) for x in times if x.startswith(('User time','System time')))/3600
        rss=int(times[-2].split()[-1])
        wall=times[-3].split()[-1]
        intro(f"* Batch {j} used [index {row['index'][:9]}](https://github.com/jjoshua2/open-problems/tree/{row['index']}) with research pin {row['pins']['research-stable'][:9]}. Native [input and build receipt](batch{j}/receipt.json) and [manifest](b{j}.sha256). Wall {wall}, {hours:.3f} CPU core hours, peak {rss} KiB. [Endpoint probes](points{j}.json) timed separately.")
    return '\n'.join(output).strip()+'\n'
def drift_table(doc):
    out=['# Matched kinetic contrasts','',
         'Kinetic and energy units are µHa/e. H denotes the gradient kinetic estimator and halfK denotes (T + H)/2. B equals T − H. Bragg is the normalized first-star power. The time contrasts are early minus late, the start contrasts uniform minus ordered. All results retain the signed weights.','']
    r=doc['results']
    rows=[]
    for k in ('Gboth','Cboth','gapboth','G10','G11','C10','C11','gap10','gap11','Gdiff','Cdiff','gapdiff'):
        d=r[k]
        e=d['mean']['E']
        rows.append([k,pair(e),f"{d['errors']['E']['maxSE']:.3f}",pair(d['time']['E']),pair(d['start']['E']),
                     pair(d['mean']['gain'],4),pair(d['mean']['gainPrice'],4),f"{d['errors']['gainPrice']['maxSE']:.4f}"])
    out+=['G means fluid, C means crystal, gap means G minus C and diff means twist 11 minus 10. Gain means Local minus Shared. The block columns are maxima over all six common widths.','']
    out+=table(['Trial','E','Block','Time','Start','Gain','Price gain','Block'],rows)
    for root in ('C11','C10','Cdiff','G11','G10'):
        out+=['## '+root,'']
        rows=[]
        for k in doc['labels']:
            n=6 if k=='Bragg' else 4 if k in ['gain','gainPrice','weak0','price'] else 2
            time=r[root]['time'][k]
            rows.append([k,*[pair(r[root][f][k],n) for f in ['mean','start','time','uniformTime','orderedTime']],
                         f'{time[2]:.{n}f}',f'[{time[3]:.{n}f}, {time[4]:.{n}f}]'])
        out+=table(['Quantity','Overall','Start','Time','Uniform time','Ordered time','Time block 512','Time deletions'],rows)
    out+=['## Original short warnings and their longer repeats','',
          'The last columns use the same 1024-cycle window length as the first warning. Adjacent windows share chains and remain descriptive. H is an additional diagnostic.','']
    rows=[]
    for k,w in doc['warnings'].items():
        n=6 if k=='Bragg' else 2
        for j,b in enumerate(w['windows'],1):
            rows.append([k+' '+str(j),pair(w['old'],n),pair(r['C11']['byBatch'][j-1][w['field']][k],n),*[pair(z,n) for z in b]])
    out+=table(['Field / batch','Old','Full','First','Second','Third','Fourth'],rows)
    return '\n'.join(out).strip()+'\n'
if __name__=='__main__':
    ap=ArgumentParser()
    ap.add_argument('--save',action='store_true')
    a=ap.parse_args()
    for filename,src in [('measurements.md',ledger(3)),('kinetics.md',drift_table(read(OUT/'three.json')))]:
        p=OUT/filename
        if a.save:
            with p.open('x') as f:
                f.write(src)
        else:
            assert p.read_text()==src
