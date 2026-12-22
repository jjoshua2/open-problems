"""Predict the odd spin quadrupole from the low wavevector portion in TRI64. Train on half of 32."""
from law64 import *
import phase
n=64;R=2*np.pi*np.linalg.inv((8*a).T)
idx=np.array([r for r in grid if tuple(r)>(0,0) and np.linalg.norm(r@R)<9],np.int32)
p=idx@R;l=np.linalg.norm(p,axis=1);lo=l<3.
v=-2/n*W(l)*np.sin(2*(np.angle(p[:,0]+1j*p[:,1])+np.pi/6))
reflected=np.rint(p@phase.reflect@np.linalg.inv(R)).astype(int)
where={tuple(t):i for i,t in enumerate(idx)}
perm=np.array([where.get(tuple(r),where.get(tuple(-r))) for r in reflected])
assert abs(v[perm]+v).max()<1e-10
sel=np.where((perm>np.arange(len(l)))&lo)[0]
def data(id):
    y=bank('f'+id)
    z=np.ascontiguousarray(y[:,:,7:].reshape(-1,n,2)@R.T)
    S=np.empty((len(z),len(idx)));libf.spinwaves(len(z),n,len(idx),int(abs(idx).max()),idx.ctypes.data,z.ctypes.data,S.ctypes.data)
    S=S.reshape(*y.shape[:2],-1)
    with np.load(cache/('form'+id+'.npz')) as u:d=u['odd'][:,:,0]*u['even'][:,:,0]
    # d=(A^2-B^2)/(A^2+B^2). For odd observables it averages over the reflection orbit.
    X=S[:,:,sel]-S[:,:,perm[sel]]
    targets=np.stack([(S-1)@(v*a) for a in [~lo,(l>=3)&(l<3.6),(l>=3.6)&(l<4.2),l>=4.2,lo,l>0]],-1)
    return X,targets,d[:,:,None]
def run():
    out={}
    for tag in ['F32','F30','F31','F33']:
        X,T,d=data(tag)
        if tag=='F32':
            a,b=X[:8],T[:8];w=d[:8]
            def fitH(ix):
                A,B,W=a[ix],b[ix],w[ix]
                u=(W*A).mean((0,1));t=(W*B).mean((0,1))
                den=np.mean(A.transpose(0,2,1)@A,0)/A.shape[1]-np.outer(u,u)
                num=np.mean(A.transpose(0,2,1)@B,0)/A.shape[1]-np.outer(u,t)
                return np.linalg.solve(den,num)
            H=fitH(np.arange(8))
            jk=np.stack([fitH(np.delete(np.arange(8),i)) for i in range(8)])
            X,T,d=X[8:],T[8:],d[8:]
        assert abs(X@H[:,4]-T[:,:,4]).max()<1e-9
        def stats(z):
            a=(z*d).mean(1);return np.stack([a.mean(0),a.std(0,ddof=1)/np.sqrt(len(a))],1)
        row=dict(bands=['tail','wing','peak','high','low','total'],obs=stats(T),forecast=stats(X@H),residual=stats(T-X@H))
        row['trainError']=((X*d).mean((0,1))@jk).std(0)*np.sqrt(7)
        row['totalError']=np.hypot(row['trainError'],row['residual'][:,1])
        print('adjusted',row['totalError'][:3]*1000,flush=True)
        print(tag,np.round(1000*np.r_[row['obs'][0],row['forecast'][0],row['residual'][0],row['obs'][2]],4),flush=True)
        out[tag]=row
    Path('spinfit/data/tri64.json').write_text(json.dumps(dict(rows=out,oddLow=len(sel),coeff=H),indent=1,default=lambda x:x.tolist())+'\n')
if __name__=='__main__':run()
