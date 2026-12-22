"""Complex extension of competition/momentum.py, with phase kinetic diagnostic."""
from three import *
def project(key,rep=2):
    rec=load(key);m=Trial108(rec['tag'],np.array(rec['p']));p=m.p
    y=bank(key);n=108;N=y.shape[0]*y.shape[1];K=5e5/n/32**2
    x=y[:,:,7:].reshape(N,n,2);cell=fc.a.copy()
    if m.tag=='stripe':cell[0]*=2
    def phase(a,b):
        return np.exp(1j*(b[:,2]-a[:,2])) if m.spin else a[:,2]*b[:,2]
    a=m.ev(x[:3])
    for u in cell:
        b=m.ev(x[:3]+u)
        assert abs(a[:,0]-b[:,0]).max()<1.e-7 and abs(phase(a,b)-1).max()<1.e-7,phase(a,b)
    seed=rec['spec'][0]+290000
    rng=np.random.default_rng(seed);sig=np.sqrt(2/(p[0]*n))
    z=rng.normal(size=(rep*N,2))*sig@np.linalg.inv(cell);z-=np.rint(z)
    mask=rng.random(rep*N)<.03;z[mask]=rng.random((mask.sum(),2))-.5
    u=z@cell;density=np.zeros(rep*N)
    for d in mom.product(range(-2,3),repeat=2):
        density+=np.exp(-np.sum((u+np.array(d)@cell)**2,axis=-1)/(2*sig*sig))
    density=.97*density+.03*(2*np.pi*sig**2)/np.linalg.det(cell)
    j=rng.choice([-1,0,1],rep*N,p=[.04,.92,.04])
    def all3(t):
        d=((t-j[:,None])*u/2).reshape(rep,N,1,2)
        return m.ev(x+d)
    l,c,r=map(all3,[-1,0,1])
    den=np.logaddexp(np.log(.92)+2*c[:,0],np.log(.04)+np.logaddexp(2*l[:,0],2*r[:,0]))
    W=phase(l,r)*np.exp(l[:,0]+r[:,0]-den)/density
    def T(z):return -K*(z[:,1]+np.sum(z[:,3:219]**2,1)+(1j*z[:,219] if m.spin else 0.))
    sam=np.stack([l,c,r])[j+1,np.arange(rep*N)]
    def avg(z):return z.reshape(rep,*y.shape[:2]).mean(0)
    assert abs(avg(sam[:,0])-y[:,:,0]).max()<1.e-7
    assert abs(avg(T(sam).real)-y[:,:,2]).max()<1.e-5
    a=avg(W.real);b=avg((W*.5*(T(l).conj()+T(r))).real)
    np.savez(cache/('weight'+key+'.npz'),a=a,b=b)
    E=leave(a*y[:,:,4]+b)/leave(a)
    ret=dict(seed=seed,rep=rep,negative=(W.real<0).mean(),Wmax=abs(W).max()/W.real.mean(),predicted=K*p[0],
         E=err(E),gain=err(leave(y[:,:,5])-E),ess=a.mean()**2/(a*a).mean(),norm=err(leave(a)))
    if m.spin:ret.update(phase=err(leave(avg(sam[:,220]))*K),imag=err(leave(avg(T(sam).imag))))
    print(key,ret,flush=True);save('project'+key,ret)
if __name__=='__main__':
    for key in sys.argv[1:]:project(key)
