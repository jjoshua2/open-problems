"""Predict high-frequency spin contrast from low spin + full charge, including delta g_c."""
from law import *
from chargetwist import make
def chargebychain(r,seed,nt):
    c=ct.CDLL('./spinfit/charge.so');c.spinwaves.argtypes=libf.spinwaves.argtypes;c.spinwaves.restype=None
    a=[]
    for j,t in enumerate([[1,0],[1,1],[0,1]][:nt]):
        key='sp'+str(r)+str(t[0])+str(t[1])+'_'+str(seed+1000*j)
        Y=bank(key);x=Y[:,:,7:].reshape(-1,120,2);p=np.ascontiguousarray(x@B.T)
        z=np.empty((len(x),len(g)));lim=int(abs(g).max())
        c.spinwaves(len(x),120,len(g),lim,g.ctypes.data,p.ctypes.data,z.ctypes.data)
        a.append(z.reshape(len(Y),-1,len(g)).mean(1))
    return np.array(a)
def measure(r,seed,nt,ref=None):
    lo=q<3;u=np.r_[[[0,0]],g[lo]];v=np.r_[[[0,0]],g];L=np.r_[True,lo]
    # Only use the original estimation stream to fix H and p. Exact low spin block.
    def H(C):
        A=np.zeros((161,161))
        for a in (g,-g):A[a[:,0],a[:,1]]=(C-1)/120
        A[0,0]=119/120
        def vals(z):return A[z[:,:,0],z[:,:,1]]
        M=vals(v[:,None]-u)+vals(v[:,None]+u);M[:,0]*=.5
        return M
    ref=ref or seed
    C0=np.load(cache/('rhoC'+str(ref)+'.npy'))
    src,F=get(r,ref,nt);s=F.mean((0,1))
    P=H(C0);D=np.linalg.solve(P[L],np.eye(L.sum()))
    # s is normalized per electron. Multiply the conditional Fourier coefficients by N.
    p=D@np.r_[-1.,s[lo]-1]
    T=P@D;assert np.max(abs(T[L]-np.eye(sum(L))))<1e-10
    _,S=get(r,seed,nt);C=chargebychain(r,seed,nt)
    delta=np.stack([np.stack([(H(c)-P)@p for c in t]) for t in C])
    smooth=S[:,:,lo]@T[1:,1:].T
    change=(delta-delta[:,:,L]@T.T)[:,:,1:]
    pred=smooth+change
    out={}
    for label,i,j in ([('11-01',1,2),('11-10',1,0),('01-10',2,0)] if nt==3 else [('11-10',1,0)]):
        z={}
        for name,b in [('tail',q>=3),('wing',(q>=3)&(q<3.6)),('peak',(q>=3.6)&(q<4.2)),('high',q>=4.2)]:
            W=weights()*b
            def obs(x):return summary((x[i]-x[j])@W)
            z[name]=dict(actual=obs(S),smooth=obs(smooth),change=obs(change),pred=obs(pred),residual=obs(S-pred),charge=obs(C))
        out[label]=z
        print(seed,label,'obs,smooth,change,residual',np.round(np.r_[tuple(z['tail'][k][1] for k in ['actual','smooth','change','residual'])]*1000,4),flush=True)
    Path('spinfit/data/conditional'+str(seed)+'.json').write_text(json.dumps(out,indent=1,default=lambda x:x.tolist())+'\n')
if __name__=='__main__':
    for z in [(32,145100000,3),(32,146100000,3,145100000),(10,157100000,2),(20,157200000,2)]:measure(*z)
