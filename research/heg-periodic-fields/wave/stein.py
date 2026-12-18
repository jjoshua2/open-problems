"""Damped integration-by-parts tests for the large kinetic discrepancy."""
from energy import *
def run(item):
    g,c,o,s=init(item);fn=Fast(g,c,o,s)
    z=np.load(cache/f'truth{item}.npz')
    y=np.load(cache/f'wave{item}.npy')
    K=5e5/g.n/g.r**2
    x=y[:,:,7:];G=z['grad'];q=(G*G).sum(2)
    u=G/np.sqrt(q)[:,:,None]
    def curvature(step,X,U,Y):
        return ((fn(X+step*U)+fn(X-step*U)).reshape(Y.shape)-2*Y)/step**2
    h=2e-4
    H=curvature(h,x,u,y[:,:,0])
    err=abs(H[:,0]-curvature(h/2,x[:,0],u[:,0],y[:,0,0])).max()
    # local - (potential + K |g|^2) = -K (lap(log psi) + 2 |g|^2).
    gap=z['local']-1e6/g.n/g.r*y[:,:,4]-K*q
    a={'raw':se(gap),'q':np.percentile(q,[50,90,99,99.9,100]).tolist(),'h_error':err}
    for factor in (1,2,4,10):
        A=g.n*g.d*factor
        m=A/(A+q)
        a[str(factor)]=se(m*gap+2*K*m*(1-m)*H)
    print(item,a,flush=True)
    save('stein_'+item,a)
if __name__=='__main__':
    for item in sys.argv[1:]:run(item)
