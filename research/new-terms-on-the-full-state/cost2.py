"""cost.py STATE.npz SAMPLES.npz MAX OUT.npz LIB.npz: true cost of the best mixtures of lib.py (one per kind of operator): H on (O psi) by differences of O psi"""
import sys,json,time,numpy as np; sys.path[:0]=[__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'../../qmbl-heg2d-pair-motion/train')]
from vmc import *; from engine import Engine
s=dict(np.load(sys.argv[1],allow_pickle=True)); c=make_cfg(**json.loads(str(s['cfg']))); p={k[2:]:np.asarray(v,float) for k,v in s.items() if k.startswith('p_')}; p=unflat(s['avg'],p,[str(k) for k in s['keys']])
A=np.load(sys.argv[2]); m=int(sys.argv[3]); x=A['x'][:m]; w=A['w'][:m]; n=c.n; nu=c.nup; E=Engine(c,p,'double'); L=float(c.L*c.rs); ns=5
I=[(a,b) for a in range(-4,5) for b in range(-4,5)]; R=sorted({a*a+b*b for a,b in I}-{0})[:ns]; St=[2*np.pi/L*np.array([v for v in I if v[0]**2+v[1]**2==r]) for r in R]
sp=np.r_[np.zeros(nu),np.ones(n-nu)]; like=(sp[:,None]==sp)&~np.eye(n,dtype=bool); opp=sp[:,None]!=sp; T=[like,opp]
ell=.35*c.rs; aa=np.where(like,1/3,1.)*~np.eye(n,dtype=bool)
def cusp(r):  # gradient of sum_pairs -a ell exp(-r/ell), the contact part of ln psi: a = 1 for opposite, 1/3 for like pairs
    d=r[:,:,None]-r[:,None]; d-=L*np.round(d/L); q=np.sqrt((d**2).sum(-1))+np.eye(n); return ((aa*np.exp(-q/ell)/q)[...,None]*d).sum(2).reshape(len(r),-1)
eps=1e-4*c.rs; 
def feats(X):
    M=len(X); Y=X[:,None]+np.concatenate([np.zeros((1,2*n)),eps*np.eye(2*n),-eps*np.eye(2*n)]); g=(E.run(p,Y.reshape(-1,2*n),1)[2].astype(float)-cusp(Y.reshape(-1,n,2))).reshape(M,-1,2*n); g0=g[:,0]; f=[];nm=[]; U=[];B=[]
    K=(g[:,1:1+2*n]-g[:,1+2*n:])/(2*eps); K=(K+K.transpose(0,2,1))/2+g0[:,:,None]*g0[:,None]; K=K.reshape(M,n,2,n,2); g0=g0.reshape(M,n,2); r=X.reshape(M,n,2); d=r[:,:,None]-r[:,None]
    for k,Q in enumerate(St):
        t=d@Q.T; G=np.cos(t).mean(-1); D=-(np.sin(t)[...,None]*Q).mean(-2); HH=-np.einsum('wijk,ka,kb->wijab',np.cos(t),Q,Q)/len(Q)
        for ty,mk in enumerate(T):
            z=f'{k+1}{"lo"[ty]}'; Gm=G*mk; Dm=D*mk[...,None]; Hm=HH*mk[...,None,None]; u=Gm.sum((1,2))/2; b=Dm.sum(2); U.append(u);B.append(b)
            f+=[u,(g0*b).sum((1,2)),np.einsum('wij,wiaja->w',Gm,K),np.einsum('wijab,wiajb->w',Hm,K),np.einsum('wijab,wiaib->w',Hm,K),np.einsum('wi,wiaia->w',Gm.sum(2),K)]
            nm+=[f'pair {z}',f'flow {z}',f'pp {z}',f'pHp ij {z}',f'pHp ii {z}',f'local kinetic {z}']
    for i in range(6):
        for j in range(i,6):
            z=nm[6*i][5:]+','+nm[6*j][5:]; f+=[(B[i]*B[j]).sum((1,2)),U[i]*U[j],np.einsum('wia,wiajb,wjb->w',B[i],K,B[j])]; nm+=['three '+z,'pairpair '+z,'flowflow '+z]
    return np.stack(f,1),nm
Z=np.load(sys.argv[5]); f,e,v,nm=Z['f'],Z['e'],Z['w'],Z['names']; f=f[len(x):] if sys.argv[2]=='s26_10.npz' else f; e=e[-len(f):]; v=v[-len(f):]; v=v/v.sum(); e=e-v@e; mu=v@f; f=f-mu; sd=np.sqrt(v@f**2); f=f/sd
kind=np.array([k.split()[0]+(' '+k.split()[1] if k[:3]=='pHp' else '') for k in nm]); kinds=list(dict.fromkeys(kind)); C=np.zeros((len(nm),len(kinds)+1)); S=(f*v[:,None]).T@f
for j in range(len(kinds)+1):
    k=np.where(kind==kinds[j])[0] if j<len(kinds) else np.arange(len(nm)); s_=S[np.ix_(k,k)]; C[k,j]=np.linalg.solve(s_+1e-2*np.trace(s_)/len(k)*np.eye(len(k)),f[:,k].T@(v*e)); C[:,j]/=np.sqrt(C[:,j]@S@C[:,j])
C/=sd[:,None]; h=.02*c.rs; F=[];H=[];t0=time.time(); shift=np.concatenate([np.zeros((1,2*n)),h*np.eye(2*n),-h*np.eye(2*n)])
for a in range(0,len(x),8):
    X=x[a:a+8]; M=len(X); y=(X[:,None]+shift).reshape(-1,2*n); l,sg=[q.reshape(M,-1) for q in E.run(p,y,0)[:2]]; rho=sg*sg[:,:1]*np.exp(l-l[:,:1]); o=E.energy(p,X); V=o[0]-o[3]-o[4]
    G=np.concatenate([feats(y[i:i+64])[0] for i in range(0,len(y),64)]); G=np.c_[np.ones(len(G)),(G-mu)@C].reshape(M,len(shift),-1)*rho[:,:,None]
    lap=(G[:,1:].sum(1)-4*n*G[:,0])/h**2; F.append(G[:,0]); H.append(-.5*lap+V[:,None]*G[:,0])
    if a%64==0: print(a,round(time.time()-t0),'check',o[0][0],H[-1][0,0],flush=True); np.savez(sys.argv[4],f=np.concatenate(F),h=np.concatenate(H),w=w[:a+M],n=n,kinds=kinds+['ALL'])
np.savez(sys.argv[4],f=np.concatenate(F),h=np.concatenate(H),w=w,n=n,kinds=kinds+['ALL'])
