# SPDX-License-Identifier: Apache-2.0
"""Independent signed finite differences at every maximum-influence production row."""
from pathlib import Path
import argparse
import json
import resource
import time
import numpy as np
from live import Response, OUT
from bridge import shifts
from paths import sha, read, eq, compact

WIDTH = (.002,.001,.0005)


def stencil(s,x):
    # Use amplitude values only in the difference quotients. Share base evaluations.
    z = [s.shared.ev(x,2),s.ev(x,2)]
    target = np.stack([v[0,5:] for v in z],axis=-1)
    T = np.array([s.kinetic(v)[0] for v in z])
    def amplitude(y):
        b = np.concatenate([s.parent.ev(v) for v in np.array_split(y,max(1,len(y)//128))])
        a = s.shared.logratio(y)
        d = s.cheap(y)@s.dw-s.offset
        return b[:,1],np.stack([b[:,0]+a,b[:,0]+a+np.tanh(d)],axis=1)
    sign,base = amplitude(x)
    eq(base[0],[v[0,0] for v in z])
    assert abs(sign[0])==1 and all(v[0,1]==sign[0] for v in z)
    traces = []
    for h in WIDTH:
        delta = np.eye(2*s.n).reshape(-1,s.n,2)*h
        y = x+np.concatenate([i*delta for i in (-2,-1,1,2)])
        w,L = amplitude(y)
        assert np.all(abs(w)==1)
        a,b,c,d = np.split((sign*w)[:,None]*np.exp(L-base),4)
        g = (a-8*b+8*c-d)/(12*h)
        kinetic = s.K*(a-16*b+30-16*c+d).sum(0)/(12*h*h)
        grad = (abs(target-g)/(1+abs(target))).max(0)
        traces.append((g,kinetic,dict(h=h,dT=kinetic-T,grad=grad,crossings=int((sign*w<0).sum()))))
    return traces,dict(sign=sign[0],logabs=base[0],T=T,errors=[z[-1] for z in traces])


def probe(s,x,y):
    w,e,t,b,old,du,price,br,_,_ = y
    V = s.parent.ev(x,2)[:,4]
    eq(V,e-t)
    parts,data = zip(*(stencil(s,u[None]) for u in x))
    assert data[0]['sign']*data[-1]['sign']==np.sign(w)
    checks = []
    for k,h in enumerate(WIDTH):
        g = np.stack([z[k][0] for z in parts])
        T = np.stack([z[k][1] for z in parts]).mean(0)
        H = s.K*g[0,:,1]@g[-1,:,1]
        P = s.K*((g[:,:,1]-g[:,:,0])**2).sum(1)
        diff = np.r_[T[0]+V.mean()-old,T[1]-t,H-t+b,T[1]-H-b,P-price]
        err = max(abs(diff).max(),max(abs(a[k][2]['dT']).max() for a in parts))
        rel = max(a[k][2]['grad'].max() for a in parts)
        checks.append(dict(h=h,reconstruction=diff,maximum=err,gradient=rel,
                           passed=bool(err<.03 and rel<1.e-5)))
    return dict(ends=data,checks=checks)


def run(root,j):
    tick = time.monotonic()
    data = {}
    for p in 'GC':
        for t in (0,1):
            name = f'{p}1{t}'
            s = Response(p,t)
            card = OUT/f'batch{j}'/(name+'.json')
            d = read(card)
            path = root/f'response{j}'/'work'/card.with_suffix('.npz')
            assert d['cfg']['models']==s.models and sha(path)==d['bank']
            with np.load(path,allow_pickle=False) as z:
                assert json.loads(z['meta'].item())==d['cfg']
                X,y = z['x'],z['rows']
            if s.crystal:
                a,h = shifts(s.parent,8*8192,d['cfg']['shift'])
            where = {}
            for k,v in d['influence'].items():
                where.setdefault(tuple(v['index']),[]).append(k)
            samples = []
            for (i,b),why in sorted(where.items()):
                x = X[i,b][None]
                if s.crystal:
                    u = i*8192+b
                    x = x+(np.array([-1,1])[:,None,None]-a[u])*h[u]/2
                r = probe(s,x,y[i,b])
                samples.append(dict(index=[i,b],row=y[i,b],which=why,**r))
                print(j,name,i,b,why,[(a['h'],round(float(a['maximum']),7),a['passed'])
                                       for a in r['checks']],flush=True)
            data[name] = dict(card=sha(card),samples=samples)
    compact(OUT/f'tails{j}.json',dict(data=data,source=sha(Path(__file__)),
        seconds=time.monotonic()-tick,peakKiB=resource.getrusage(0).ru_maxrss))


if __name__=='__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('base',type=Path)
    ap.add_argument('j',type=int,choices=(1,2))
    a = ap.parse_args()
    run(a.base,a.j)
