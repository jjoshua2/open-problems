"""Independent NumPy log magnitude checks of the 26-electron comparison paths."""
from compare import *
from evaluator import angular,make
from itertools import product
def check(n,r):
    g=Gas(26,r);p=dict(np.load(f'../ng{n}.npz'))
    x=samples(g)[:12,0].copy()
    if n==45:
        f=make(26,r)
        a=np.array([f(p,q*r) for q in x])
        b=draw(g,p['coeff'],2,x=x)
        assert np.all(a[:,0]==b[:,1])
        return max(abs(a[:,1]-b[:,0]))
    g.z=p;g.p=np.concatenate([p[k] for k in ['u_par','u_anti','eta_par','eta_anti','p']])
    par=np.r_[g.p,np.zeros(4),g.r*g.L/2]
    c=np.r_[np.zeros(14),p['agp_bcs'],p['agp_g1']]
    z=np.zeros((len(x),55))
    agp.nodes(26,g.r,par.ctypes.data,len(x),x.ctypes.data,1,c.ctypes.data,z.ctypes.data)
    logs=amplitude(g,x,np.zeros(41))[:,0]+features(g,x,True)[:,0,0]+z[:,0]
    k=2*np.pi/g.L
    grid=np.asarray([v for v in product(range(-5,6),repeat=2) if v>(0,0)])
    m=(grid**2).sum(1);shells=np.unique(m)
    same=(np.arange(26)<13);same=same[:,None]==same[None,:]
    def single(q):
        d=q[:,None]-q;d-=g.L*np.round(d/g.L)
        dist=r*np.linalg.norm(d,axis=2)
        rc=g.L*r/2
        def poly(key,gamma=0):
            a=p[key]
            if gamma:a=np.insert(a,1,(3*rc*rc*a[0]-gamma)/rc**3)
            return np.minimum(dist-rc,0)**3*np.polynomial.polynomial.polyval(dist,a)
        eta=np.where(same,poly('eta_par'),poly('eta_anti'))
        y=q+(eta[:,:,None]*d).sum(1)
        J=np.where(same,poly('u_par',1/3),poly('u_anti',1))[np.triu_indices(26,1)].sum()
        J+=angular(np,dict(angular=reference(g),ext=p['cext']),d,same,g.L)
        for l,w in enumerate(p['p']):
            ph=q@(k*grid[m==shells[l]].T)
            J+=w*(abs(np.exp(1j*ph).sum(0))**2-26).sum()
        dy=y[:13,None]-y[13:]
        mat=1+p['agp_g1'][0]*np.exp(-((1-np.cos(k*dy))/k**2).sum(2))
        for l,w in enumerate(np.r_[np.ones(3),p['agp_bcs']]):
            mat+=2*w*np.cos(dy@(k*grid[m==shells[l]].T)).sum(2)
        s,a=np.linalg.slogdet(mat)
        return s,J+a-12*np.log(2)
    a=np.array([single(q.reshape(26,2)) for q in x])
    assert np.all(a[:,0]==z[:,1])
    return max(abs(a[:,1]-logs))
if __name__=='__main__':
    a={n:check(n,r) for n,r in [(42,30),(41,20),(45,10)]}
    print(a);assert max(a.values())<1e-7
    store('parity',a)
