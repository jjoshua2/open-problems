# SPDX-License-Identifier: Apache-2.0
"""Independent confirmation of one angular multiplier by both directions."""
import resource
import time
import numpy as np
from base21 import (Path,N,RS,K,L,C,OUT,TMP,Parent,eq,read,sha,compact,settings,
                    ratio_rows,enrich,bank,save,sample,_motion,q)
from fit21 import Square
from full import transform
from paths import average
from control import points,check

KEY='mix'


class Trial(Parent):
    def __init__(self):
        super().__init__()
        self.a=Square()
        z=read(OUT/'angfit.json')['models'][KEY]
        self.w=np.asarray(z['w'])[None]
        self.c=z['offset']
        self.cap=z['cap']
        self.ids.extend([sha(OUT/'angfit.json'),sha(Path('work/range12/two.so'))])
        self.extra=self.u
        self.key=KEY

    def u(self,x):
        # MH uses the complete value. The reversible proposal uses just Parent.ev.
        v=self.a(x)@self.w[0]-self.c
        return self.cap*np.tanh(v/self.cap)

    def deriv(self,x):
        raw=self.a(x,2,self.w)[:,0]
        raw[:,0]-=self.c
        return transform(raw,1.,self.cap)

    def log(self,x):
        z=super().log(x)
        z[:,0]+=self.u(x)
        return z

    def both(self,x):
        p,e,T=super().evaluate(x)
        v=self.deriv(x)
        eq(v[:,0],self.u(x))
        a=p.copy()
        a[:,0]+=v[:,0]
        a[:,5:]+=v[:,2:]
        price=K*np.sum(v[:,2:]**2,axis=1)
        diff=-K*(v[:,1]+2*np.sum(p[:,5:]*v[:,2:],1))-price
        return a,e+diff,T+diff,p,e,T,v[:,0],price

    def evaluate(self,x):
        return self.both(x)[:3]


def reduce(y,seconds):
    w,e,T,B,g,E,P,u,c=y[:,:,:9].transpose(2,0,1)
    back=w*np.exp(-2*u)
    obs=dict(E=ratio_rows(e,w),T=ratio_rows(T,w),B=ratio_rows(B,w),V=ratio_rows(e-T,w),
             tail=ratio_rows(g>30,w),parent=ratio_rows(E,back),price=ratio_rows(c,w),
             tilted=ratio_rows(E+c,w),reverse=ratio_rows(e+c,back))
    forms={k:{k:1} for k in obs}
    forms.update(gain={'parent':1,'tilted':-1},rawGain={'parent':1,'E':-1},
                 localCheck={'E':1,'tilted':-1},backCheck={'reverse':1,'parent':-1})
    return enrich(obs,forms,seconds,['B','localCheck','backCheck'])


def direct(s,i):
    key=f'mixNew{i}'
    cfg=settings(s,21033000+i,i,1024,1024,64)
    cfg['code']['window21/checkmix21.py']=sha(Path(__file__))
    if (OUT/(key+'.json')).exists():
        _,_,d=bank(key,False)
        assert d['cfg']==cfg
        return d
    start=time.monotonic()
    x,info=sample(s,cfg)
    mc=time.monotonic()-start
    pts=x.reshape(-1,N,2)
    rows=[]
    for j in range(0,len(pts),256):
        a,e,T,p,E,P,u,c=s.both(pts[j:j+256])
        # The auxiliary density is the parent gradient norm for both labels.
        w=1/(1+q(p)/C) if i else np.ones(len(e))
        rows.append(np.c_[w,e,T,T-K*q(a),q(a)/N,E,P,u,c,q(p)/N])
    y=np.concatenate(rows).reshape(*x.shape[:2],10)
    sec=time.monotonic()-start
    o=reduce(y,sec)
    d=dict(**o,info=info,seconds=sec,sampleSeconds=mc,motion=_motion(x,key),maxq=y[:,:,4].max(),
           maxParentQ=y[:,:,9].max(),maxChange=abs(y[:,:,7]).max())
    save(key,cfg,x,y,d)
    print(key,sec,d['stats']['E']['value'],d['stats']['gain']['value'],d['flags'],flush=True)
    return read(OUT/(key+'.json'))


def forward(s,i):
    assert i in (5,6)
    key=f'parent{i}'
    x,y,d=bank(key)
    assert d['cfg']==settings(Parent(),21030100+i,i%2,1024,1024,64)
    start=time.monotonic()
    rows=[]
    pts=x.reshape(-1,N,2)
    for k in range(0,len(pts),256):
        raw=s.a(pts[k:k+256],1,s.w)[:,0]
        raw[:,0]-=s.c
        v=transform(raw,1.,s.cap)
        rows.append(np.c_[v[:,0],K*np.sum(v[:,2:]**2,axis=1)])
    u,c=np.vstack(rows).reshape(*x.shape[:2],2).transpose(2,0,1)
    w,e=y[:,:,:2].transpose(2,0,1)
    obj=dict(parent=ratio_rows(e,w),tilted=ratio_rows(e+c,w*np.exp(2*u)))
    forms=dict(parent={'parent':1},tilted={'tilted':1},gain={'parent':1,'tilted':-1})
    card=enrich(obj,forms,d['seconds']+time.monotonic()-start)
    print(key,card['stats']['gain']['value'],card['flags'],flush=True)
    return dict(**card,key=key,bank=d['bank'],seconds=time.monotonic()-start)


def main():
    s=Trial()
    if not (OUT/'mixcheck.json').exists():
        check(s,points('pilot1'),s.evaluate,'mix')
    jobs=[forward(s,i) for i in (5,6)]+[direct(s,i) for i in (0,1)]
    seen=set()
    for key in [f'parent{i}' for i in range(7)]+[f'mixNew{i}' for i in range(2)]:
        job=read(OUT/(key+'.json'))
        keys=job['motion']['chainIDs']+[job['cfg']['seed']]
        assert len(keys)==len(set(keys)) and seen.isdisjoint(keys)
        seen.update(keys)
    out=dict(ids=s.ids,forward=jobs[:2],direct=[j['bank'] for j in jobs[2:]],
             parentMeans=average(jobs[:2]),targetMeans=average(jobs[2:]),
             together=average([dict(stats={'gain':j['stats']['gain']}) for j in jobs])['gain'],
             peakKiB=resource.getrusage(0).ru_maxrss)
    print('new only',out['together'],flush=True)
    compact(OUT/'mixResult.json',out)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
