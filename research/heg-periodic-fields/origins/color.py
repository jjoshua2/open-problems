"""Normalized tensor selection rules, exact balanced null, actual distorted states."""
from phonons import *
from itertools import permutations
sys.path.insert(0,'shells')
from features import feat,a3,old,cache
sys.path.insert(0,'stiffness')
from analyze import jk,leave
def ideal():
    ring=np.arange(6)*np.pi/3
    table={};err=0
    for name,X in dict(TRI=np.column_stack([np.cos(ring),np.sin(ring)]),SC=np.vstack([np.eye(3),-np.eye(3)]),
                BCC=np.array(list(product([-1,1],repeat=3)))/np.sqrt(3)).items():
        z,d=X.shape;g=X@X.T;h=(d*g*g-1)/(d-1)
        j,k,l=np.array(list(permutations(range(z),3))).T
        records={}
        for a,b in combinations(range(z),2):
            for p in (2,z-2):
                s=np.full(z,-1 if p==2 else 1);s[[a,b]]*=-1;Z=s.sum();assert Z==2*p-z
                v=np.array([(s[j]*s[k]*s[l])@g[j,k],(s[j]*s[k]*s[l])@h[j,k],s[l]@g[j,k],(s[j]*s[k])@g[j,k]])
                F1=8*(1+g[a,b]);F2=8*(1+h[a,b])
                pred=[Z*(F1-z+2),Z*(F2-z+2),-Z*(z-2),(z-2)*(F1-z)]
                err=max(err,np.max(abs(v-pred)))
                records[f'{p},{g[a,b]:.6f}']=v.tolist()+[v@[-1,.5,1/3,-.25]]
        table[name]=records
    assert err<1e-10
    return dict(values=table,error=err)
def configurations(count,r):
    x,L,k,w,A,T,U,phase,P,omega,G=modes(3,3)
    n=len(x);key=np.rint(x@np.linalg.inv(L)*6).astype(int)
    ids={tuple(v):i for i,v in enumerate(key)}
    index=np.array([[ids[tuple(z)] for z in (key-a)%6] for a in key])
    H=-A[index];H[np.arange(n),np.arange(n)]=A.sum(0)
    eig,B=np.linalg.eigh(H.transpose(0,2,1,3).reshape(n*3,n*3));B=B[:,3:]
    u=np.random.default_rng(72411).normal(size=(count,len(eig)-3))@(B/np.sqrt(2*np.sqrt(eig[3:]*r))).T
    return x,L,u.reshape(-1,n,3),T[index.T],B,np.sqrt(eig[3:])
def analyze(x,win,energy=None):
    F=[];Q=[];D=[];n=54
    for pos in range(0,len(x),96):
        a=feat(x[pos:pos+96].reshape(-1,n*3),3,win)
        D.append(a[:,[2,11],0].copy())
        a=a[:,[0,1,4,5,6,10]]
        F.append(a[:,:,0].copy());g=a[:,:,1:];Q.append(g@g.transpose(0,2,1))
    F=np.vstack(F);Q=np.vstack(Q);G=Q.mean(0)
    E=F.mean(0);g=G[0,1]
    d2,pair2=np.vstack(D).mean(0)
    ans=dict(mean=E.tolist(),charge2=d2,pair2=pair2,pair2Null=-d2/(n-1),random=(np.array([E[1],d2,E[1],E[1]])*np.array([3/((n-1)*(n-3))]*2+[-1/(n-1)]*2)).tolist(),
        beta=-g/G[0,0],R2=g*g/G[0,0]/G[1,1],V=E[2:]@[-1,.5,1/3,-.25])
    if energy is None:return ans
    e,r=energy;m=e.shape[0]//2;K=5e5/n/r**2
    J=len(F)//2;ec=e.ravel()[:J];f=F-F[:J].mean(0)
    b=f[:J].T@(ec-ec.mean())/J
    M=K*Q[:J].mean(0)
    choices={'plus':[0,0,-1,.5,1/3,-.25],'minus':[0,0,-1,-.5,1/3,-.25],'dip':[0,0,1,0,0,0],
       'quad':[0,0,0,1,0,0],'freeSpin':[2,3,4,5],'charge':[0,1],'both':list(range(6))}
    val={}
    for tag,t in choices.items():
        if tag in ('both','freeSpin','charge'):
            u=np.zeros(6);u[t]=-np.linalg.solve(M[t][:,t],b[t])
        else:
            t=np.array(t);u=-t*(t@b)/(t@M@t)
        # Bounded log, same on all states.
        z=f[J:]@u;w=np.exp(2*np.arcsinh(z))
        cost=K*((Q[J:]@u)@u)/(1+z*z)
        def av(y):return leave(y.reshape(m,-1).mean(1))
        gain=av(e[m:])-av(w*(e[m:].ravel()+cost))/av(w)
        val[tag]=dict(gain=jk(gain),ess=w.mean()**2/np.mean(w*w),u=u.tolist(),pred=-u@b)
    ans['fit']=val
    return ans
if __name__=='__main__':
    x,L,u,*_=configurations(2048,90)
    out=dict(ideal=ideal())
    for tag,win in [('tight',(a3,2.4,2.4-a3)),('mid',(a3,2.8,2.8-a3)),('wide',old)]:
        a=dict(neel=analyze(x[None],win),phonon=analyze(x+u,win))
        print(tag,'phonon',np.round(a['phonon']['mean'],2),[round(a['phonon'][k],5) for k in ['beta','R2']],flush=True)
        for r in (90,30):
            y=np.load(cache/('fluid54_%d.npy'%r))
            v=analyze(y[:,:,7:].reshape(-1,54,3),win,(y[:,:,5],r))
            print(tag,r,np.round(v['mean'],2),np.round([v['beta'],v['R2']],5),np.round([w['gain'] for w in v['fit'].values()],3).tolist(),flush=True)
            a['fluid%d'%r]=v
        out[tag]=a
        (dest/'color.json').write_text(json.dumps(out,indent=1))
