# SPDX-License-Identifier: Apache-2.0
"""Descriptive partition of an observed gain. No fit or test of an additional trial."""
import argparse
import json
from pathlib import Path
import time
import resource
import numpy as np
from order import geometry
from star import triangles, moments
from fit import CAP, OUT, K, load, state
from gram import gram
from screen import step, change
from paths import read, compact, sha, eq
from stats31 import ratio_rows, summarize, pool

NAMES = ['gain','pair','residual','pairPrice','residualPrice','pairNorm','residualNorm','mixed']


def project(p):
    # Project the actual bounded log increment on the pair-gradient span.
    # This auxiliary inner product is positive. It defines coordinates only.
    w,c,inputs,digest = step(p)
    basis = state(p,0).parent.basis
    keep = np.array([a.startswith('pair_') for a in basis.names])
    d = int(keep.sum())
    assert d==345 and CAP==1.
    H = np.zeros((d+2,d+2))
    seen = set()
    for t in (0,1):
        X,y,meta = load('M',p,t,seen)
        assert meta['bankSHA']==inputs[t]['bankSHA']
        idx = ((np.arange(48)+.5)*X.shape[1]/48).astype(int)
        q = abs(y[:,idx,0]).ravel()
        q = K*q/(2*q.sum())
        x = X[:,idx].reshape(-1,128,2)
        for i in range(0,len(x),16):
            h = slice(i,i+16)
            z = basis.ev(x[h])[:,:,2:]
            D = basis.ev(x[h],w)
            raw = D[:,2:]
            F = change(basis,x[h],w,c)[:,2:]
            eq(F,raw*(1-np.tanh(D[:,:1]-c)**2),1.e-10)
            g = np.concatenate((z[:,keep],F[:,None],(F-raw)[:,None]),1)
            H += gram(g*np.sqrt(q[h])[:,None,None])
    scale = np.sqrt(np.diag(H)[:d])
    M = H[:d,:d]/np.outer(scale,scale)
    lo,hi = np.linalg.eigvalsh(M)[[0,-1]]
    assert lo>1.e-9
    h = H[:d,d]
    a = np.linalg.solve(M,h/scale)/scale
    eq(H[:d,:d]@a,h,1.e-10)
    inc = np.zeros_like(w)
    inc[keep] = a
    return dict(pair=inc,model=digest,minEigen=lo,maxEigen=hi,pairNorm=h@a,
                totalNorm=H[d,d],capChange=H[d+1,d+1],relativePair=h@a/H[d,d])


def collapse(x,n):
    # Last axis uses 2 endpoint masses and first moments, then price sums,
    # then n groups of weight, old E, F_pair and old E times F_pair.
    a,b,e0,e1,P,Q,R = np.moveaxis(x[...,:7],-1,0)
    assert min(a.min(),b.min())>0
    gain = e0/a-(e1+P)/b
    _,weights = np.polynomial.legendre.leggauss(n)
    w,e,u,eu = np.moveaxis(x[...,7:].reshape(*a.shape,n,4),-1,0)
    assert w.min()>0
    cov = (eu-(e/w)*u)/w
    pair = -(cov@weights)-Q/b
    return np.stack((gain,pair,gain-pair,Q/b,(P-Q)/b,R/b,(P+R-2*Q)/b,(Q-R)/b),-1)


def sums(w,e,f,u,P,Q,R,n):
    v = w*np.exp(-2*f)
    h = [v,w,v*e,w*e,w*P,w*Q,w*R]
    nodes,_ = np.polynomial.legendre.leggauss(n)
    for r in nodes:
        b = w*np.exp((r-1)*f)
        h.extend((b,b*e,b*u,b*e*u))
    return np.stack(h,-1).reshape(8,16,512,-1).sum(2)


def stats(x,n):
    def leaves(q):
        a = q.sum((0,1))
        return collapse(a,n),collapse(a-q.sum(1),n)
    def se(y):
        return np.sqrt(len(y)-1)*y.std(0)
    v,d = leaves(x)
    _,b = leaves(x.reshape(-1,1,x.shape[-1]))
    u,c = leaves(x[::2])
    o,k = leaves(x[1::2])
    early,late = np.split(x,2,axis=1)
    i,h = leaves(early)
    j,l = leaves(late)
    return dict(val=v,se=se(d),minDelete=d.min(0),maxDelete=d.max(0),block=se(b),
                start=u-o,startSE=np.hypot(se(c),se(k)),time=i-j,timeSE=se(h-l))


def run(root,j,p,t,proj):
    tick = time.monotonic()
    name = f'{p}1{t}'
    card = OUT/f'batch{j}'/(name+'.json')
    d = read(card)
    path = root/f'response{j}'/'work'/card.with_suffix('.npz')
    assert sha(path)==d['bank']
    with np.load(path,allow_pickle=False) as z:
        X,y = z['x'],z['rows']
        assert d['cfg']==json.loads(z['meta'].item())
    w,_,_,_,e,f,P,br,_,_ = y.transpose(2,0,1)
    inc,c,_,digest = step(p)
    assert digest==proj['model']==d['cfg']['models'][-1]
    B = state(p,t).parent.basis
    dw = np.asarray(proj['pair'])
    L,groups,_,_ = geometry(128)
    fixed = np.array([[2,1]])@groups['Bragg'][:2]/8
    q = np.vstack([fixed,groups['minimum']])
    coords = q@L.T/(2*np.pi)
    eq(coords,np.rint(coords))
    lattice,_ = triangles(128)
    aux,order = [],[]
    for x in X:
        a = change(B,x,inc,c)
        b = B.ev(x,dw)
        g = a[:,2:]
        h = b[:,2:]
        aux.append(np.c_[a[:,0],b[:,0],K*(g*g).sum(1),K*(g*h).sum(1),K*(h*h).sum(1)])
        z = abs(np.exp(1j*x@q.T).mean(1))**2
        # Charge power per electron, S(q)/N. Distinct triplets exclude all repeated labels.
        m = np.vstack([moments(v,lattice) for v in np.array_split(x,32)])
        order.append(np.c_[z[:,0],z[:,1:].mean(1),m[:,0,0],m[:,0,1],m[:,1,1],m[:,0,1]-m[:,1,1]])
    a,u,cost,Q,R = np.array(aux).transpose(2,0,1)
    eq(a,f,1.e-9)
    eq(cost,P,1.e-9)
    e = e+29221.
    u -= u.mean()
    s = sums(w,e,f,u,P,Q,R,12)
    results = stats(s,12)
    eq(results['val'][0],d['stats']['gainPrice']['value'][0])
    eq(results['se'][0],d['stats']['gainPrice']['value'][1])
    coarse = stats(sums(w,e,f,u,P,Q,R,6),6)
    sensitivity = max(abs(results[k]-coarse[k]).max() for k in results)
    eq(np.array(order)[:,:,2],br,1.e-10)
    obs,forms = {},{}
    for k,a in zip(('fixed','minimum','Bragg','triple','tilt','excess'),np.moveaxis(order,-1,0)):
        obs[k] = ratio_rows(a,w)
        obs[k+'Old'] = ratio_rows(a,w*np.exp(-2*f))
        forms[k] = {k:1}
        forms[k+'Change'] = {k:1,k+'Old':-1}
    d = summarize(obs,forms)
    # Save half-chain totals for independent signed deletion replay.
    ret = dict(card=sha(card),quadratureChange=sensitivity,results=results,
               sums=s.reshape(8,2,8,-1).sum(2),order=d,seconds=time.monotonic()-tick)
    print(j,p,t,np.round(results['val'][:3],5),sensitivity,round(ret['seconds'],1),flush=True)
    return ret


def combine(jobs):
    data = {}
    for p in ('G','C','gap'):
        for tw in ('10','11','both'):
            a = [((1 if p!='gap' or k[1]=='G' else -1)/2/(2 if tw=='both' else 1),v['results'])
                    for k,v in jobs.items() if (p=='gap' or k[1]==p) and (tw=='both' or int(tw)==10+k[2])]
            z = {}
            for metric in ('val','start','time','se','block','startSE','timeSE'):
                values = np.array([c*np.asarray(d[metric]) for c,d in a])
                z[metric] = values.sum(0) if metric in ('val','start','time') else np.linalg.norm(values,axis=0)
            data[p+tw] = z
    return data


def collect():
    jobs = {}
    for j in (1,2):
        for p in 'GC':
            for t in (0,1):
                stem = f'{p}1{t}'
                d = read(OUT/f'parts{j}{stem}.json')
                assert d['card']==sha(OUT/f'batch{j}'/(stem+'.json'))
                x = np.asarray(d['sums'])
                for k,val in stats(x,12).items():
                    if k!='block':
                        eq(val,d['results'][k])
                jobs[j,p,t] = d
    a = combine(jobs)
    b = pool({i:d['order'] for i,d in jobs.items()},list(jobs[1,'G',0]['order']['forms']))
    for label in ('Gboth','Cboth','gapboth'):
        print(label,np.round(a[label]['val'],6),np.round(a[label]['se'],6))
    return dict(names=NAMES,credit=a,order=b)


if __name__=='__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--base',type=Path)
    ap.add_argument('--save',action='store_true')
    a = ap.parse_args()
    if a.base:
        for p in 'GC':
            fit = OUT/f'project{p}.json'
            if not fit.exists():
                compact(fit,project(p))
            for j in (1,2):
                for t in (0,1):
                    dest = OUT/f'parts{j}{p}1{t}.json'
                    if not dest.exists():
                        o = run(a.base,j,p,t,read(fit))
                        o.update(projection=sha(fit),source=sha(Path(__file__)),
                                 peakKiB=resource.getrusage(0).ru_maxrss)
                        compact(dest,o)
    data = collect()
    target = OUT/'parts.json'
    if a.save:
        compact(target,data)
    else:
        assert read(target)==json.loads(json.dumps(data,default=lambda x:x.tolist()))
