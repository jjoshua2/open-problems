# SPDX-License-Identifier: Apache-2.0
"""Measure Full against Small and Flex using only A5–8 with the original density."""
import json
from pathlib import Path
import resource
import time
import numpy as np
from carry import terms, analyze, STATES, read
from score import candidate
from stats31 import combine
from train import OUTPUT, compact, load, register, sha


def run():
    jobs={}
    seen=set()
    for p in 'GC':
        pack=candidate(p,128)
        for job in pack[3]['jobs']:
            register(job,seen)
        for i in (5,6,7,8):
            for t in (0,1):
                start=time.monotonic()
                x,y,b,info=load(p,i,t)
                register(info,seen)
                key=info['key']
                card=OUTPUT/('f'+key+'.json')
                code={k:sha(Path('flex24',k)) for k in ['forward.py','carry.py','angular.cpp','angular.py']}
                code.update(fit=pack[-1])
                if card.exists():
                    job=read(card)
                    assert job['source']==info and job['code']==code
                    jobs[p,i,t]=job
                    continue
                z=terms(x,pack,31)
                old=read(Path('motion/data','stats_'+key+'.json'))
                original=read(OUTPUT/('change'+key+'.json'))
                assert original['cfg']['fit']==code['fit']
                duration=time.monotonic()-start
                laws={}
                for law,v in [('E',y)]+([('bounded',b)] if p=='C' else []):
                    result=analyze(v,z,old,law,duration,i in (5,8))
                    for u,m in [('gainSmall','gaincubic'),('small','cubic'),('smallT','shiftedT')]:
                        np.testing.assert_allclose(result['stats'][u]['value'],
                            original['laws'][law]['stats'][m]['value'],rtol=0.,atol=2.e-7)
                    laws[law]=result
                seconds=time.monotonic()-start
                job=dict(source=info,code=code,laws=laws,seconds=seconds,peakKiB=resource.getrusage(0).ru_maxrss)
                jobs[p,i,t]=job
                compact(card,job)
                print(key,seconds,result['stats']['gainFull']['value'],flush=True)
    def pooled(p,stages,tw,law):
        group=[jobs[p,i,t]['laws'][law if p=='C' else 'E']['stats'] for i in stages for t in tw]
        return {k:combine([(1/len(group),j[k]) for j in group]) for k in group[0]}
    groups={}
    for name,ii in [('all',[5,6,7,8]),('HMC',[6,7]),('MALA',[5,8]),('A5',[5]),('A8',[8])]:
        groups[name]={}
        for law in ('bounded','E'):
            cell=groups[name][law]={}
            for k,t in [('both',[0,1]),('10',[0]),('11',[1])]:
                g,c=[pooled(p,ii,t,law) for p in 'GC']
                delta={j:combine([(1,g[j]),(-1,c[j])]) for j in g}
                cell[k]=dict(G=g,C=c,gap=delta)
                if k=='both':
                    print(name,law,*(u['full']['value'] for u in [g,c,delta]))
    flags={job['source']['key']+k:d['flags'] for job in jobs.values() for k,d in job['laws'].items() if d['flags']}
    compact(OUTPUT/'forward.json',dict(groups=groups,flags=flags,
        seconds=sum(j['seconds'] for j in jobs.values()),peakKiB=max(j['peakKiB'] for j in jobs.values())))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    run()
