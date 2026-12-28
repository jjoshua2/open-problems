# SPDX-License-Identifier: Apache-2.0
"""Small globally bounded positive Rayleigh-Ritz solve and transfer check."""
from itertools import product
from pathlib import Path
import argparse
import resource
import time
import numpy as np

from contrast import BASIS,fields,meta,cases,heldout
from coupled import CAP
from paths import WORK,TMP,DIR,eq,read,sha,guard,panels,quality,enrich,compact
from stats31 import ratio_rows

POS=.75/(-np.expm1(-CAP))
NEG=.75/np.expm1(CAP)
MAXIMUM=1+.75*np.exp(CAP)


def bounds(c):
    lower=np.where(c>0,-CAP,CAP)
    return np.array([1+c@np.expm1(x) for x in (lower,-lower)])


def search(H,S):
    # Solve on the whole span and each face of the asymmetric weighted l1 ball.
    k=len(H)
    eig=np.linalg.eigvalsh(S)
    assert eig.min()>1.e-11
    trials=[]
    for signs in product((-1,0,1),repeat=k-1):
        full=not any(signs)
        if full:
            V=np.eye(k)
        else:
            cols=[]
            for i,s in enumerate(signs):
                if s:
                    u=np.zeros(k)
                    u[0]=1.
                    u[i+1]=POS if s>0 else -NEG
                    cols.append(u)
            V=np.array(cols).T
        L=np.linalg.cholesky(V.T@S@V)
        A=np.linalg.solve(L,V.T).T
        h=A.T@H@A
        vals,vecs=np.linalg.eigh((h+h.T)*.5)
        for lam,u in zip(vals,vecs.T):
            coeff=A@u
            if abs(coeff[0])<1.e-10:
                continue
            c=coeff[1:]/coeff[0]
            lim=bounds(c)
            if lim[0]<.25-2.e-10:
                continue
            assert lim[1]<MAXIMUM+1.e-9
            v=np.r_[1.,c]
            eq(v@H@v/(v@S@v),lam,2.e-9)
            trials.append(dict(c=c,face=signs,energy=lam,bounds=lim))
    return dict(**min(trials,key=lambda x:x['energy']),feasible=len(trials),spectrum=eig)


def toy():
    # A rank-one ground state, then an optimum in the middle of a face.
    S=np.eye(4)
    v=np.array([1.,.15,-.2,.01])
    r=search(-np.outer(v,v),S)
    eq(r['c'],v[1:])
    e=search(-np.diag([0.,1.,1.,1.]),S)
    eq(e['energy'],-POS**2/(1+POS**2))
    v=np.r_[1.,POS,POS]
    m=search(-np.outer(v,v),np.eye(3))
    eq(m['c'],[POS/2,POS/2])
    return [r,e,m]


def data(rs,idx):
    sys=meta(rs,idx)
    key=sys['key']
    stat=read(DIR/f'contrast{key}.json')
    path=TMP/f'contrast{key}.npy'
    assert stat['stamp']==sys and stat['cache']==sha(path)
    V,M=fields(np.load(path,allow_pickle=False))
    with np.load(WORK/(key+'.npz'),allow_pickle=False) as arch:
        y=arch['rows']
        assert np.isfinite(y).all()
    z=y[:,:,0]
    if rs==32:
        eq(y[:,:,5],V[:,:,1],1.e-9)
        e=y[:,:,4]
        z=z*np.exp(-2*y[:,:,5])
    else:
        e=y[:,:,1]
    eq(np.average(e,weights=z),stat['stats']['Wide']['value'][0])
    return key,np.exp(V),M,z,e,stat


def matrices(idx):
    key,f,M,w,e,stat=data(31,idx)
    w=w.ravel()/w.sum()
    f=f.reshape(len(w),-1)
    M=M.reshape(len(w),len(BASIS),len(BASIS))
    b=np.c_[np.ones(len(w)),f-1.]
    S=(w[:,None]*b).T@b
    E=w@e.ravel()
    H=(b.T*(w*(e.ravel()-E)))@b
    H[1:,1:]+=np.einsum('m,mi,mj,mij->ij',w,f,f,M)
    for i,name in enumerate(BASIS):
        v=np.zeros(len(S))
        v[0]=v[1+i]=1
        eq(E+(v@H@v)/(v@S@v),stat['stats'][name]['value'][0])
    return dict(S=S,H=H,E=E,key=key,source=sha(DIR/f'contrast{key}.json'))


def solve(records):
    H,S=[np.mean([r[k] for r in records],axis=0) for k in ('H','S')]
    best=search(H,S)
    sub=np.ix_([0,4],[0,4])
    control=search(H[sub],S[sub])
    control['c']=np.r_[np.zeros(3),control['c']]
    return dict(full=best,scale=control)


def fit():
    start=time.monotonic()
    jobs={}
    for p in 'GC':
        rows=[matrices(idx) for idx in cases(31,[]) if idx[3]==p]
        z=solve(rows)
        z['dropDynamics']=[solve(rows[:i]+rows[i+2:]) for i in (0,2,4)]
        jobs[p]=dict(rows=rows,**z)
        print(p,z['full'],z['scale'],flush=True)
    compact(DIR/'ritzFit.json',dict(test=toy(),jobs=jobs,script=sha(Path(__file__)),
            seconds=time.monotonic()-start,peakKiB=resource.getrusage(0).ru_maxrss))


def score(rs,idx,fit):
    start=time.monotonic()
    p=idx[3]
    params=fit['jobs'][p]
    key,f,M,w,e,stat=data(rs,idx)
    file=DIR/f'ritz{key}.json'
    src=sha(DIR/f'contrast{key}.json')
    code=sha(DIR/'ritzFit.json')
    if file.exists():
        j=read(file)
        assert j['src']==src and j['fit']==code
        return j
    obj=dict(Wide=ratio_rows(e,w))
    for i,name in enumerate(BASIS):
        obj[name]=ratio_rows(e+M[:,:,i,i],w*f[:,:,i]**2)
    scales={}
    for name in ['full','scale']:
        c=np.array(params[name]['c'])
        r=1+(f-1.)@c
        assert .25-1.e-9<=r.min()<=r.max()<=MAXIMUM+1.e-9
        gradcoef=f*c/r[:,:,None]
        price=np.einsum('mti,mtj,mtij->mt',gradcoef,gradcoef,M)
        assert price.min()>-1.e-8
        obj[name]=ratio_rows(e+price,w*r*r)
        obj[name+'Price']=ratio_rows(price,w*r*r)
        scales[name]=[r.min(),r.max()]
    forms={k:{k:1} for k in obj}
    for base in ('Wide',*BASIS,'scale'):
        forms['vs'+base.capitalize()]={base:1,'full':-1}
    forms['scaleVsMixed']={'mixed':1,'scale':-1}
    j=enrich(obj,forms,time.monotonic()-start)
    for name in ('Wide',*BASIS):
        eq(j['stats'][name]['value'],stat['stats'][name]['value'])
    out=dict(**j,key=key,scales=scales,src=src,fit=code,seconds=time.monotonic()-start,
             peakKiB=resource.getrusage(0).ru_maxrss)
    compact(file,out)
    return out


def study(rs,reps):
    frozen=read(DIR/'ritzFit.json')
    assert frozen['script']==sha(Path(__file__))
    for z in frozen['jobs'].values():
        for d in z['rows']:
            assert d['source']==sha(DIR/('contrast'+d['key']+'.json'))
    jobs={}
    for idx in cases(rs,reps):
        jobs.setdefault(idx[0],{})[idx[1:]]=score(rs,idx,frozen)
    result={}
    for n,j in jobs.items():
        v=heldout(j) if rs==31 else panels(j)
        result[n]=dict(panels=v,diagnostics=quality(j,'full'),seconds=sum(z['seconds'] for z in j.values()),
                       peakKiB=max(z['peakKiB'] for z in j.values()))
        for p in ['G','C','gap']:
            print(n,p,*(v['all'][p][k]['value'] for k in ('full','vsShort','vsMixed','vsScale')),flush=True)
    compact(DIR/(f'ritz{rs}_'+''.join(map(str,reps))+'.json'),result)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('op',choices=['fit','study'])
    ap.add_argument('rs',nargs='?',type=int,choices=[31,32])
    ap.add_argument('rep',type=int,nargs='*')
    args=ap.parse_args()
    guard(args.rep)
    if args.op=='fit':
        fit()
    else:
        assert args.rs and (args.rs==32)==bool(args.rep)
        study(args.rs,args.rep)
