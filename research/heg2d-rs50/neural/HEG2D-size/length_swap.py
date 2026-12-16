# SPDX-License-Identifier: Apache-2.0
"""Separate Fourier, neural and nodal changes with the fixed-node energy identity."""
from length_score import *
from first_core import nb,nn,njit,prange
from base import weights
from length_step import pool
@njit(cache=True,parallel=True)
def neural(x,p):
    a=np.empty((len(x),53))
    for i in prange(len(x)):
        g,l,o=nn.corr_derivs(x[i],p[3],p[4],p[5])
        a[i,0]=o[:64]@p[5]
        a[i,1:]=g
    return a
def shell(x,b):
    t=x@nb.G.T
    v=np.cos(t)
    u=np.sin(t)
    c=v.sum(1)
    s=u.sum(1)
    w=b[nb.SH]
    a=(c*c+s*s-26)@w
    g=(2*w*(v*s[:,None]-u*c[:,None]))@nb.G
    return np.column_stack([a,g.reshape(-1,52)])
def swap(k):
    r,x,_,_,_=source(k,1)
    t=np.load(folder/f'{k}1.npz')
    orig=dict(zip(labels,t['z'],strict=True))
    A=window(k,1)
    out={}
    for j in range(2):
        a,b=[f'{n}{j}_120' for n in ['plasma','shift']]
        p,q=at(a,r),at(b,r)
        d=q[2][:8]-p[2][:8]
        h=shell(x,d)
        f=neural(x,q)-neural(x,p)
        s=1e6/(52*(L*r/50)**2)
        w=weights(orig[a][:,:,0].ravel())
        def dot(u,v):
            cov=w@(u[:,0]*v[:,0])-(w@u[:,0])*(w@v[:,0])
            kinetic=s*w@np.sum(u[:,1:]*v[:,1:],1)
            return np.array([cov,kinetic])
        G=dot(h,h)
        F=dot(f,f)
        C=dot(h,f)
        out[str(j)]=dict(shell=G,net=F,total=G+F+2*C,corr=C/np.sqrt(G*F),projection=-C/G)
        for tag,v in [('full',d),('half',d/2),('quarter',d/4),('second',d*np.eye(8)[1]),('reverse',-d)]:
            name=b if tag=='reverse' else a
            par=at(name,r)
            par[2][:8]+=v
            y=shell(x,v)
            z=orig[name]
            check=logs(x[:12],par)-logs(x[:12],at(name,r))
            np.testing.assert_allclose(y[:12,0],check,atol=1e-8)
            cand=z+np.column_stack([2*y[:,0],s*(y[:,1:]**2).sum(1)]).reshape(z.shape)
            P=pressure(par,x[::80])
            g=cs.compare([z,cand],{0:1,1:-1},A['ok'] and P<0 and A['pressure'][name]<0)
            out[f'{j}_{tag}']=dict(pressure=P,arm=cs.describe(cand),**g)
    return out
def combine(rows):
    return {r:{n:pool([rows[k][n] for k in pair]) for n in rows['a'] if '_' in n}
            for r,pair in [('50','ab'),('42','cd')]}
if __name__=='__main__':
    import json
    for k in (sys.argv[1:] or runs):
        out=swap(k)
        save(folder/f'{k}_swap.json',out)
        print(k,out['0'],out['0_full']['value'],flush=True)
    if all((folder/f'{k}_swap.json').exists() for k in runs):
        save(folder/'swaps.json',combine({k:json.loads((folder/f'{k}_swap.json').read_text()) for k in runs}))
