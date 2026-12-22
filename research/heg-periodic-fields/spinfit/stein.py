"""Check the kinetic identity with test vectors damped at nodes."""
from run import *
def stein(id,tag):
    a=initcase(id);m=model(a);q=np.array(get(tag)['params'])
    z=bank(tag);x=z[:,:,7:].reshape(-1,m.n*m.d);K=m.K
    v=m.ev(q,x);g=v[:,3:];A=(g*g).sum(1);T=K*A
    assert np.max(abs(T-z[:,:,3].ravel()))<1.e-5
    # directional log derivative along unit gradient in scaled coordinates
    w=g/np.sqrt(A)[:,None];step=np.minimum(0.0001,.002/np.sqrt(A))
    def sec(h):
        return ((m.ev(q,x+h[:,None]*w)[:,3:]-m.ev(q,x-h[:,None]*w)[:,3:])*w).sum(1)/(2*h)
    curvature=K*sec(step)
    def report(a):return err(leave(a.reshape(z.shape[:2])))
    out={}
    for b in [0.,400.,1000.,2500.,5000.,10000.]:
        f=b/(b+T) if b else np.ones_like(T)
        u=f*(-K*v[:,1]-2*T+2*(1-f)*curvature)
        out[str(b)]=dict(mean=report(u),normalized=report(u/f.mean()),weight=f.mean(),std=u.std())
    print(tag,[np.round(v['normalized'],3).tolist() for v in out.values()],flush=True)
    put('stein'+tag,out)
if __name__=='__main__':
    for a in sys.argv[1:]:stein(*a.split('/'))
