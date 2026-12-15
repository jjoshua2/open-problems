# SPDX-License-Identifier: Apache-2.0
"""Amplitude fitting at finite displacement, with basis and parameter restrictions."""
from finite_coupled import *
def basis_options(kind):
    ids=basis(kind)
    for name,ix in [('all',np.arange(len(ids))),('pairs',np.where(ids<M)[0]),('diagonal',np.where(np.r_[np.ones(M,bool),I==J][ids])[0])]:
        yield name,ix
def reduced(z,ix):
    l,F,E,G,Q=z
    return l,F[:,ix],E,G[:,ix],Q[:,ix][:,:,ix]
def score(z,a,s,stride):
    y=get(s)
    ref=np.c_[y[5],y[3]][::stride]
    z=objective(a,z,False)
    w=softmax(z[:,0])
    return [float(w@z[:,1]-softmax(ref[:,0])@ref[:,1]),float(1/(len(w)*(w@w)))]
def design():
    rows=list(map(read,train))
    for name,r in [('moderate',.1),('strong',.05)]:
        p=fit_metric(rows,'charge',r)[P:]
        yield name,p,int(np.ceil(bound(p)/.8)),'charge'
    for name,t in [('pure',8),('long',12)]:
        yield name,np.r_[0.,0.,t,np.zeros(9)],int(np.ceil(t*.53/.8)),'charge'
    p=fit_metric(rows,'spin',.1)[P:]
    yield 'magnetic',p,int(np.ceil(bound(p)/.8)),'spin'
def solve(pool,name,p,n,k,stride):
    assert bound(p)/n<.81
    zs=list(batches(pool,train,stride,p,n,k))
    pars={}
    for tag,ix in basis_options(k):
        if k=='spin' and tag=='all':continue
        sub=[reduced(z,ix) for z in zs]
        reg=.04 if k!='spin' else .25
        opt_a=opt(sub,reg)
        a=np.zeros(P)
        a[basis(k)[ix]]=opt_a
        scores=[score(z,opt_a,s,stride) for s,z in zip(train,sub)]
        pars[tag]=dict(a=a.tolist(),scores=scores,reg=reg)
        print(name,n,tag,np.round(np.mean(scores,0),3),np.round(np.array(scores)[:,0],2),round(np.linalg.norm(a),2),flush=True)
    (here/f'{name}.json').write_text(json.dumps(dict(p=p.tolist(),n=n,k=k,pars=pars,stride=stride),indent=2))
if __name__=='__main__':
    with ProcessPoolExecutor(5) as pool:
        for name,p,n,k in design():solve(pool,name,p,n,k,2)
