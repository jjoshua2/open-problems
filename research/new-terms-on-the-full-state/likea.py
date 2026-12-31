import sys,numpy as np,scipy.linalg as sl
A=np.load(sys.argv[1]); n=int(A['n']); f,h,w=A['f'],A['h'],A['w']; N=len(w); u=1e6/n; W=w/w.sum(); E0=W@h[:,0]; h=h-E0*f; mu=W@f; f=f-mu*np.r_[0,np.ones(f.shape[1]-1)]; h=h-np.outer(h[:,0],mu*np.r_[0,np.ones(f.shape[1]-1)]); sd=np.sqrt(W@f**2); f=f/sd; h=h/sd; print(N,'samples',E0*u)
al=np.arange(N); G=np.array_split(np.random.default_rng(1).permutation(N),16); T=list(range(1,21)); S=list(range(21,41))
T=[k for k in T if (k-1)%10<8]; S=[k for k in S if (k-1)%10<8]
def mats(i,k): v=w[i]/w[i].sum(); F=(v*h[i,0])@f[i][:,k]; H=(f[i][:,k]*v[:,None]).T@h[i][:,k]; s=(f[i][:,k]*v[:,None]).T@f[i][:,k]; m=v@f[i][:,k]; return F-m*(v@h[i,0]),(H+H.T)/2,s-np.outer(m,m)
for rg in (1e-2,1e-3,1e-4):
  R={}
  for name,k in {'spin0':[41],'T':T,'S':S,'TS':T+S,'spin0+T':T+[41],'spin0+S':S+[41],'spin0+TS':T+S+[41]}.items():
    def sol(i): F,H,s=mats(i,k); return -np.linalg.solve(H+rg*np.median(np.diag(H))*np.diag(np.r_[np.ones(len(k)-1),0 if k[-1]==41 else 1]),F)
    gain=lambda i,c:(lambda F,H,s:-(2*F@c+c@H@c)/(1+c@s@c)*u)(*mats(i,k))
    held=np.mean([gain(g,sol(np.setdiff1d(al,g))) for g in G]); J=[gain(np.setdiff1d(al,g),sol(np.setdiff1d(al,g))) for g in G]; R[name]=J; print(f'ridge {rg:.0e} {name:9s} gain in sample {gain(al,sol(al)):7.2f} +- {np.sqrt(15*np.var(J)):.2f}  held out {held:7.2f}')
  d=np.array(R['spin0+TS'])-R['spin0']; print('   TS beyond spin0, in sample: %.2f +- %.2f'%(d.mean(),np.sqrt(15*d.var())))
