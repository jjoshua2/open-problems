"""sla.py OUT.npz: weights of the parts and the energy of the best mixture. <f_j H psi> from f_j times the local energy of psi (no noise from the zeros), the rest symmetrised"""
import sys,numpy as np,scipy.linalg as sl
A=np.load(sys.argv[1]); n=int(A['n']); f,h,w=A['f'],A['h'],A['w']; u=1e6/n; N=len(w); E0=w@h[:,0]/w.sum(); h=h-E0*f; mu=w@f/w.sum(); al=np.arange(N); G=np.array_split(np.random.default_rng(1).permutation(N),16)
print(N,'samples',E0*u,'weight of the shells 1 2 4 5 8 in psi',np.round(mu[1:],4),'rest q=0',round(1-mu[1:].sum(),4))
def mats(i):
    W=w[i]/w[i].sum(); g,hh=f[i],h[i]; H=(g*W[:,None]).T@hh; S=(g*W[:,None]).T@g; H=(H+H.T)/2; H[0]=H[:,0]=W@(g*hh[:,:1]); m=S[0].copy(); T=np.eye(len(m)); T[1:,0]=-m[1:]; return T@H@T.T,T@S@T.T
def low(i):
    H,S=mats(i); H=H-0*S; v,C=sl.eigh(H,S); return (v[0]-H[0,0])*u
H,S=mats(al)
for j in range(1,f.shape[1]):
    F=lambda i:(lambda H,S:H[0,j]/np.sqrt(S[j,j])*u)(*mats(i)); J=[F(np.setdiff1d(al,g)) for g in G]; k=H[j,j]/S[j,j]*u; print('shell',j,'force %.1f +- %.1f'%(F(al),np.sqrt(15*np.var(J))),'cost %.0f'%k,'gain alone %.2f'%(F(al)**2/k))
J=[low(np.setdiff1d(al,g)) for g in G]; print('best mixture, in sample: %.2f +- %.2f'%(low(al),np.sqrt(15*np.var(J))))
