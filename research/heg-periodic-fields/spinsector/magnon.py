"""Spin-summed one- and two-spin-wave trials from a saturated fermionic parent.
At fixed x, eliminate the symmetric and one-body pieces before applying S-.
No fitting, spin sampling or new Markov chains. Energies in microhartree per electron.
"""
from three import *
def modes(x,q):
    n=x.shape[-2];k2=q@q
    a=np.exp(1j*(x@q));z=a.sum(-1);b=z[...,None].conj()*a
    A=n-abs(z)**2/n;T=np.full_like(A,k2*(n-1))
    # Unordered edges cos(q.(x_i-x_j)). C C^T = (n-2)I + 11^T for incidence C.
    t=abs((a*a).sum(-1))**2
    r=b.real-1
    D=(n*n+t-2*n)/4-((r*r).sum(-1)-r.sum(-1)**2/(2*(n-1)))/(n-2)
    g=(n*n-t)*.5
    J=k2*(g-(g+(1-2/(n-1))*(b.imag**2).sum(-1))/(n-2))
    return A,T,D,J
def check():
    # Explicit spin sums and directional derivatives of both projected coefficients.
    import itertools
    n=8;x=np.random.default_rng(72).normal(size=(n,2));q=np.array([.57,-.21])
    i,j=np.triu_indices(n,1);cine=np.eye(n)[i]+np.eye(n)[j]
    R=np.eye(len(i))-cine@np.linalg.solve(cine.T@cine,cine.T)
    def coeff(x):
        a=np.exp(1j*x@q);w=R@np.cos((x[i]-x[j])@q)
        assert np.linalg.norm(cine.T@w)<1.e-12
        return a-a.mean(),w
    def spin(m):
        l=np.asarray(list(itertools.combinations(range(n),m)))
        a=np.eye(n)[l].sum(1)
        return a,a[:,i]*a[:,j]
    def Casimir(m):
        a,c=spin(m);a1,_=spin(m-1)
        r=(a1@a.T==m-1).astype(float);s=n/2-m
        return r.T@r+s*(s+1)*np.eye(len(a))
    a,b=coeff(x);F=spin(4);S2=Casimir(4)
    signs=[]
    for j0,(u,v) in enumerate(zip(F,(a,b))):
        w=u@v;S=n//2-1-j0;signs.append(np.max(abs(S2@w-S*(S+1)*w)))
    out=[np.vdot(a,a).real,0.,b@b,0.]
    for e in np.eye(2*n).reshape(-1,n,2)*.00001:
        for k,(v,w) in enumerate(zip(coeff(x+e),coeff(x-e))):
            out[1+2*k]+=np.linalg.norm(v-w)**2/(.00002**2)
    d=max(abs(np.array(out)-modes(x,q)))
    assert d<1.e-8 and max(signs)<1.e-10
    return dict(fd=d,S2=signs)
def mag(key):
    hexag=key=='hexFM0';y=bank(key if hexag else 'race'+key);n=(y.shape[-1]-7)//2
    cell=np.array({64:8*fc.a,128:fc.L,108:L}[n]);rec=load(key)
    p=np.array(rec['history'][-1]['p'] if n==64 else rec['p'])
    assert p[99]==n
    x=np.ascontiguousarray(y[:,:,7:]);f=np.empty((*y.shape[:2],3,2*n+1))
    tr.slope(n,y.shape[0]*y.shape[1],n,cell.ctypes.data,p.ctypes.data,x.ctypes.data,f.ctypes.data)
    B=2*np.pi*np.linalg.inv(cell.T);v=np.array(list(mom.product(range(4),range(-3,4),repeat=1)))
    v=v[(v[:,0]>0)|(v[:,1]>0)];q=v@B;u=q[(q*q).sum(1).argmin()]
    assert abs(cell@u/(2*np.pi)-np.round(cell@u/(2*np.pi))).max()<1.e-9
    a,t,d,j=modes(x.reshape(*x.shape[:2],n,2),u)
    meta=dict(n=n,q=u,q2=u@u,rows={})
    for rs in [30,31,32,33]:
        K=5.e5/n/rs**2
        v=np.r_[rs-32,[np.sqrt(rs/32)-1]*2]@f;w=np.exp(2*(v[:,:,0]-v[:,:,0].mean()))
        e=y[:,:,2]*(32/rs)**2+y[:,:,4]*(32/rs)+K*(v[:,:,1:]**2).sum(2)
        E=leave(w*e)/leave(w)
        if not hexag:assert abs(E[0]-load('trend'+key)['rows'][str(rs)]['E'][0])<1.e-6
        out=dict(E=err(E))
        for name,Q,G in [('one',a,t),('two',d,j)]:
            q=leave(w*(Q*e+K*G))/leave(w*Q)
            out[name]=dict(E=err(q),cost=err(q-E),kinetic=err(K*leave(w*G)/leave(w*Q)))
        meta['rows'][rs]=out
    print(key,meta['q2'],meta['rows'][32])
    return meta
if __name__=='__main__':
    save('magnon',dict(check=check(),**{k:mag(k) for k in ['FM32','LFM0','LFM1','hexFM0']}))
