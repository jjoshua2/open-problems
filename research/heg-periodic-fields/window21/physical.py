# SPDX-License-Identifier: Apache-2.0
"""Motion and structure at actual square reciprocal vectors, plus kinetic balance."""
import sys
import numpy as np
from base21 import bank,ratio_rows,compact,OUT,N,L,RS,K,enrich,sha
from paths import average


def audit(key,seen):
    x,y,d=bank(key)
    c=d['cfg']
    keys=d['motion']['chainIDs']+[c['seed']]
    assert set(keys).isdisjoint(seen) and len(set(keys))==len(keys)
    seen.update(keys)
    w=y[:,:,0]
    obs={}
    shells=(1,2,16,17,18,20,25)
    for q in shells:
        waves=np.array([(a,b) for a in range(6) for b in range(-5,6)
                        if a*a+b*b==q and (a>0 or b>0)])
        power=[]
        for v in waves:
            z=np.exp((2j*np.pi/L)*(x@v))
            power.append(abs(z.sum(2))**2/N)
        s=np.stack(power)
        obs[f's{q}']=ratio_rows(s.mean(0),w)
        if q==1:
            m=(np.abs(np.diff(s,axis=-1))>1.e-11).any(0)
            runs=[np.diff(np.r_[-1,np.flatnonzero(row),len(row)]).max()-1 for row in m]
            assert m.sum(1).min()>0
            motion=dict(minMoves=m.sum(1).min(),maxHold=max(runs),rate=m.mean())
    obj=enrich(obs,{k:{k:1} for k in obs},d['seconds'])
    obj.pop('sums')
    return dict(**obj,motion=motion,id=d['bank'])


def physical(keys,name):
    seen=set()
    from base21 import Parent,read
    first=read(OUT/(keys[0]+'.json'))['cfg']
    ids=Parent(first['phase']).ids
    cfg=[read(OUT/(key+'.json'))['cfg'] for key in keys]
    assert all((d['ids'],d['phase'],d['n'],d['rs'])==(ids,first['phase'],N,RS) for d in cfg)
    out={k:audit(k,seen) for k in keys}
    av=average(list(out.values()))
    summary=average([bank(k,False)[2] for k in keys])
    mode={str(g):average([bank(k,False)[2] for k,c in zip(keys,cfg) if c['guide']==g])
          for g in set(c['guide'] for c in cfg)}
    results=dict(physical=out,mean=av,base=summary,byGuide=mode)
    print(name,summary['E']['value'],summary['B']['value'],av['s1']['value'])
    compact(OUT/(name+'.json'),results)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    physical(sys.argv[2:],sys.argv[1])
