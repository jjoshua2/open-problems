"""Frozen tests on new candidate banks. Replace one mixed nodal term at a time."""
import bankprep as bp, mixed
from bridge_wc import *
def inputs(tag):
    h=bp.get(tag);a=h.a;m=h.m;h.tag=tag
    s=load('fresh'+tag);p=np.array(s['p'])
    lib=ct.CDLL(('./competition/direct' if a.d==3 else './spinsector/wide')+m.key+'.so')
    lib.sample.argtypes=m.lib.sample.argtypes;lib.sample.restype=None;m.lib=lib
    h.fresh=p;h.base=p[h.i:h.i+3].copy()
    h.lin=load('project'+tag.replace('direct',''));h.y=bank('fresh'+tag)
    return h
def variant(h,nodes,relax):
    a=h.a
    p=h.fresh.copy()
    if relax:
        d=-(np.array(h.lin['projection'])@(nodes-h.base))[:-4]
        z=np.load(cache/('triBase'+h.tag.replace('direct','')+'.npz'))
        n=len(z['f'])//2;w=z['base'].ravel()[:n];c=w@z['f'][:n,:-4]/w.sum()
        s=load('scalar'+h.tag)['models']['P2' if a.d==3 else 'G15']
        x=h.t[:-4]+s['step'][:-18]
        def add(d):
            co=np.zeros(a.size);co[h.ix]=x+d
            return mixed.assemble(a,dict(t=co,offset=h.offset+s['offset']-d@c,shape='P30'))
        p[:-3]+=add(d)-add(d*0)
    p[h.i:h.i+3]=nodes
    return p
def measure(h,y,p):
    log,sg,E=h.m.evalenergy(p,y)
    w=1/(h.c+y[:,:,3]);r=sg*y[:,:,1]*np.exp(log-y[:,:,0]);e=y[:,:,5]
    def jack(t,z=w):return leave(t*z)/leave(z)
    wt=w*r*r
    raw=jack(e)-jack(E,wt)
    herm=raw+leave(w*r*(E-e))/leave(wt)
    return dict(gain=err(raw),hermitian=err(herm),zero=err(jack(r*(E-e))),ess=wt.mean()**2/(wt*wt).mean(),
                cross=(r<0).mean(),wmax=wt.max()/wt.mean())
def main(tag):
    h=inputs(tag);y=h.y
    assert abs(measure(h,y[:4,:3],h.fresh)['gain'][0])<1e-6
    a=h.lin;r=np.array(a['profile']);Q=np.array(a['schur']);B=np.array(a['raw'])
    M=Q+.08*np.diag(B.diagonal())
    def fit(A):
        A=np.asarray(A,dtype=float).reshape(-1,3).T
        v=-A@np.linalg.solve(A.T@M@A,A.T@r)
        return v*min(.85,.15/max(abs(v)))
    if h.a.d==3:
        g,b,c=h.base
        runs=[('noP',[g,b,0],False),('noPcomp',[g,b,0],True),('noG',[0,b,c],False),
              ('noR',[g,0,c],False),('refitGR',fit(np.eye(3)[:2]),True),('none',[0,0,0],True)]
    else:
        f=fit([-.49,1,0]);u=fit(np.eye(3)[:2])
        runs=[('flip',f,True),('GR',u,True),('fixed',f,False),('R',fit([0,1,0]),True),
              ('more',2*f,True),('all',a['assess']['joint']['node'],True)]
    out={}
    for name,v,relax in runs:
        v=np.array(v);p=variant(h,v,relax)
        s=measure(h,y,p)
        out[name]=dict(node=v,compensate=relax,**s)
        print(tag,name,np.round(v,6),np.round([*s['gain'],*s['hermitian'],s['ess'],s['cross']],5),flush=True)
        store('ablate'+tag,out)
if __name__=='__main__':
    for k in sys.argv[1:]:main(k)
