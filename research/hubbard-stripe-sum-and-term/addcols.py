"""s2.npz lacks the numbers that depend on the place in the stripe, so the present state is not in its columns: recompute the response columns from the saved configurations (the costly E0 columns are kept)."""
import sys, time, numpy as np, prf; sys.path.insert(1,'/home/user/rt2'); import lfit
from sym import Sym
S=Sym('r12x12_126_U8.npz'); R=S.R; C,c0=S.C,S.c0; T=6; z=dict(np.load('s2.npz')); X=z['xs']; lab,n=lfit.groups(1,R.ncl,ch=lfit.NM,iso=False,pos=True); lab=lab.reshape(R.ncl,6,128)[:,:R.nsh].ravel(); print('classes',n,'spread of the present numbers inside a class',max(np.ptp(C[lab==k]) for k in range(n) if (lab==k).any()),abs(C[lab<0]).max(),flush=True)
M=np.zeros((len(lab),n)); k=lab>=0; M[np.flatnonzero(k),lab[k]]=1; A,B=[],[]; t=time.time()
for i in range(0,len(X),64):
    x=X[i:i+64]; v=[];ph=[];F=[];Hf=[];E=[]
    for j in range(T): q,sg=S.apply(S.perm(0,j),0,x); f,h,e,l,sn=R.feat(q); l0=l if j==0 else l0; v.append(sg*sn*np.exp(l-l0)); ph.append(c0+f@C); F.append(f@M); Hf.append(h@M); E.append(e)
    v=np.stack(v,1); D=np.sqrt(((v*np.stack(ph,1))**2).sum(1)); w=(v/D[:,None])[:,:,None]; A.append((np.concatenate([np.stack(F,1),np.ones((len(x),T,1))],2)*w).astype(np.float32)); B.append((np.concatenate([np.stack(Hf,1),np.stack(E,1)[:,:,None]],2)*w).astype(np.float32))
A=np.concatenate(A);B=np.concatenate(B); print('agreement of the kept columns',abs(A[...,-1]-z['a'][...,-2]).max(),time.time()-t); z['a']=np.concatenate([A,z['a'][...,-1:]],2); z['b']=np.concatenate([B,z['b'][...,-1:]],2); z['lab']=lab; np.savez('s2full.npz',**z)
