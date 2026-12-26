"""Keep magnitude fixed and restore parent signs. Compare the two exploratory protocols."""
from envelope import Point,estimator,coefficients,read
from joint import data,contrast
from analyze import save
import numpy as np
import csv

def restore(p,d):
    # Post-hoc diagnostic only. For a zero sum use zero.
    return np.sign(p.A)*abs(p.A+d)-p.A

def compare(ly,source):
    seeds=(735,791,933,1619 if ly==16 else 1613)
    a,b,j,m=data(ly,seeds) if source=='mixture' else read(ly,source=='rep')
    w=np.ones(8) if ly==16 else np.sqrt([1.,2.,1.])
    typ='bridge' if source=='rep' else source
    x,y=Point(a,w,typ),Point(b,w,typ)
    c=coefficients()
    def pair(rule):return x.response(rule,ly,c),y.response(rule,ly,c)
    d,f=pair('half')
    mixed=pair('mixed')
    for lam in [.5,.1,1.]:
        def measure(delta):return estimator(x,y,j,m,ly*6,*delta,lam)
        trial=measure((d,f))
        fixed=measure((restore(x,d),restore(y,f)))
        shift,error,_=contrast((1,trial),(-1,fixed))
        gain,se,_=contrast((1,fixed),(-1,measure(mixed)))
        if lam==.5:
            print(ly,source,'half over restored, restored over mixed (millionths)',
                  np.round(1e6*np.array([-shift,error,-gain,se]),4),flush=True)
        yield dict(ly=ly,source=source,aux=lam,flips_y=int(((y.A+f)*y.A<0).any(-1).sum()),
                   half_minus_restored=shift,se=error,restored_minus_mixed=gain,restored_se=se)

def rows(file):
    with open(file) as f:return list(csv.DictReader(f))

def summary():
    # Exploratory summary after inspecting the groups. No inverse-variance weighting.
    bridge=rows('envelope.csv')
    mix=rows('envelope_replay.csv')
    for ly in ('16','32'):
        for lam in ('0.5','0.1','1.0'):
            def keep(r):return r['ly']==ly and r['rule']=='half' and r['aux']==lam
            b=[r for r in bridge if keep(r)]
            z,=[r for r in mix if keep(r) and r['seed'].startswith('(')]
            assert len(b)==(2 if ly=='16' else 1)
            w=np.array([.5/len(b)]*len(b)+[.5])
            r=dict(ly=ly,aux=lam)
            for key in ('delta','vs_mixed'):
                h=-w@np.array([float(v[key]) for v in b+[z]])
                e=np.linalg.norm([a*float(v[key+'_se']) for a,v in zip(w,b+[z])])
                r['gain_'+key]=h;r['se_'+key]=e
            print(ly,lam,'equal protocols, over raw, over mixed',np.round([1e6*q for q in list(r.values())[2:]],3))
            yield r

if __name__=='__main__':
    out=[]
    for ly,tags in [(16,['bridge','rep','mixture']),(32,['bridge','mixture'])]:
        for tag in tags:out.extend(compare(ly,tag))
    save('envelope_signs.csv',out)
    save('envelope_summary.csv',list(summary()))
