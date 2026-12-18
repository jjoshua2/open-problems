from energy import *
lib.refresh.argtypes=[I,I,R,P,I,P,I,I,I,R,P,P]
lib.refresh.restype=None
def run(item):
    g,c,o,s=init(item)
    a=Fast(g,c,o,s)
    z=np.load(cache/f'truth{item}.npz')
    y=np.load(cache/f'wave{item}.npy')[:,::3]
    x=y[:,:,7:].copy()
    K=5e5/g.n/g.r**2
    def measures(X,G,ell,E,V):
        q=(G*G).sum(2)
        u=G/np.sqrt(q)[:,:,None]
        h=.0002
        H=((a(X+h*u)+a(X-h*u)).reshape(q.shape)-2*ell)/h**2
        delta=E-1e6/g.n/g.r*V-K*q
        m=1/(1+q/(2*g.n))
        return dict(local=E,log=ell,gap=delta,damped=m*delta+2*K*m*(1-m)*H,norm2=q,tail=(q>600).astype(float))
    before=measures(x,z['grad'][:,::3],y[:,:,0],z['local'][:,::3],y[:,:,4])
    acc=np.zeros(x.shape[:2])
    lib.refresh(g.n,g.u,float(g.r),g.p.ctypes.data,o,c.ctypes.data,821000,acc.size,20,.048,x.ctypes.data,acc.ctypes.data)
    b=g.draw(x=x).reshape(*acc.shape,-1)
    d=layer(g,c,o,x).reshape(*acc.shape,-1)
    G=b[:,:,6:]+d[:,:,2:]
    E=b[:,:,5]-K*(d[:,:,1]+((2*b[:,:,6:]+d[:,:,2:])*d[:,:,2:]).sum(2))
    after=measures(x,G,b[:,:,0]+d[:,:,0],E,b[:,:,4])
    ans=dict(accept=acc.mean(),before={k:se(v) for k,v in before.items()},after={k:se(v) for k,v in after.items()},delta={k:se(v-before[k]) for k,v in after.items()})
    print(item,ans,flush=True)
    save('refresh_'+item,ans)
if __name__=='__main__':
    for item in sys.argv[1:]:run(item)
