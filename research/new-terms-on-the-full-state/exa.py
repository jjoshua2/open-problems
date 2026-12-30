"""exa.py OUT.npz: energies of best mixtures, cross-validated (weights from 7/8 of the samples, energy from the rest), relative to psi and the spin-0 part"""
import sys,numpy as np,scipy.linalg as sl
A=np.load(sys.argv[1]); n=int(A['n']); f,h,w=A['f'],A['h'],A['w']; u=1e6/n; N=len(w); K=(f.shape[1]-2)//3; B=np.random.default_rng(1).permutation(N); G=np.array_split(B,16)
E0=(w@h[:,0])/w.sum(); h=h-E0*f; mu=(w@f)/w.sum(); print(N,'samples',E0*u,'spin <S2>',n/2-mu[1])
for j in range(2,f.shape[1]): h[:,j]-=mu[j]*h[:,0]; f[:,j]-=mu[j]
def fit(i,k):
    W=w[i]/w[i].sum(); g,hh=f[i][:,k],h[i][:,k]; H=(g*W[:,None]).T@hh; S=(g*W[:,None]).T@g; d=np.sqrt(np.diag(S)); v,C=sl.eigh((H+H.T)/2/np.outer(d,d),S/np.outer(d,d)+1e-9*np.eye(len(k))); return v[0],C[:,0]/d
def en(i,k,c): a,b=f[i][:,k]@c,h[i][:,k]@c; return w[i]*a*b,w[i]*a*a
al=np.arange(N); s=lambda t,ks=range(K):[2+3*k+t for k in ks]
sets={'psi':[0],'spin0 (c free)':[0,1],'+ plain factors':[0,1]+s(1)+s(2),'+ exchanges by distance':[0,1]+s(0),'+ both':[0,1]+s(0)+s(1)+s(2),'plain factors, no exchange':[0]+s(1)+s(2)}
for m in [m for m in (3,5) if m<=K]: sets[f'+ both, {m} stars']=[0,1]+s(0,range(m))+s(1,range(m))+s(2,range(m)); sets[f'+ plain, {m} stars']=[0,1]+s(1,range(m))+s(2,range(m))
R={}
for name,k in sets.items():
    v,c=fit(al,k); a=np.zeros(N);b=np.zeros(N)
    for i in G: tr=np.setdiff1d(al,i); _,cc=fit(tr,k); cc=cc/np.sqrt(sum(en(tr,k,cc)[1])/w[tr].sum()); a[i],b[i]=en(i,k,cc)
    R[name]=(a,b); print(f'{name:30s} in sample {v*u:8.2f}  held out {a.sum()/b.sum()*u:8.2f}')
def diff(A_,B_):
    F=lambda i:(R[A_][0][i].sum()/R[A_][1][i].sum()-R[B_][0][i].sum()/R[B_][1][i].sum())*u
    J=[F(np.setdiff1d(al,g)) for g in G]; print(f'{A_} minus {B_}: {F(al):.2f} +- {np.sqrt(15*np.var(J)):.2f}')
diff('spin0 (c free)','psi'); diff('+ plain factors','spin0 (c free)'); diff('+ exchanges by distance','spin0 (c free)'); diff('+ both','+ plain factors')
for m in [m for m in (3,5) if m<=K]: diff(f'+ both, {m} stars',f'+ plain, {m} stars')
