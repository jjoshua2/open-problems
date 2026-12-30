import sys,numpy as np,scipy.linalg as sl
A=np.load(sys.argv[1]); n=int(A['n']); nd=int(A['nd']); f,h,w=A['f'],A['h'],A['w']; u=1e6/n; N=len(w); G=np.array_split(np.random.default_rng(1).permutation(N),16); al=np.arange(N)
W=w/w.sum(); E0=W@h[:,0]; h=h-E0*f; mu=W@f; print(N,'samples',E0*u,'rms local energy per electron',np.sqrt(W@h[:,0]**2)*u)
for j in range(1,f.shape[1]): h[:,j]-=mu[j]*h[:,0]; f[:,j]-=mu[j]; print(j,'force',(W@(f[:,j]*h[:,0]))/np.sqrt(W@f[:,j]**2)*u,'+-',np.std(w*f[:,j]*h[:,0])/np.sqrt(N)/w.mean()/np.sqrt(W@f[:,j]**2)*u,'cost',(W@(f[:,j]*h[:,j]))/(W@f[:,j]**2)*u)
def fit(i,k):
    q=w[i]/w[i].sum(); g,hh=f[i][:,k],h[i][:,k]; H=(g*q[:,None]).T@hh; S=(g*q[:,None]).T@g; d=np.sqrt(np.diag(S)); v,C=sl.eigh((H+H.T)/2/np.outer(d,d),S/np.outer(d,d)+1e-7*np.eye(len(k))); return v[0],C[:,0]/d
pl=list(range(1+nd,f.shape[1])); sets={'psi':[0],'plain':[0]+pl}
for j in range(nd): sets[f'd{j+1}']=[0,1+j]
sets['all d']=list(range(1+nd)); sets['all d + plain']=list(range(f.shape[1])); R={}
for name,k in sets.items():
    v,c=fit(al,k); a=np.zeros(N);b=np.zeros(N)
    for i in G: tr=np.setdiff1d(al,i); _,cc=fit(tr,k); y=f[tr][:,k]@cc; cc=cc/np.sqrt(w[tr]@y**2/w[tr].sum()); s,t=f[i][:,k]@cc,h[i][:,k]@cc; a[i],b[i]=w[i]*s*t,w[i]*s*s
    R[name]=(a,b); F=lambda i:(a[i].sum()/b[i].sum()-(w[i]@h[i,0])/w[i].sum())*u; J=[F(np.setdiff1d(al,g)) for g in G]; print(f'{name:16s} in sample {v*u:8.2f}  held out {F(al):8.2f} +- {np.sqrt(15*np.var(J)):.2f}')
