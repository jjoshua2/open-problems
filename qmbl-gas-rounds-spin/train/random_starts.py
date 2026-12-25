# from random places with plain moves of all electrons, as the official sampler: do all walkers come to rest?  rand.py STATE walkers moves
import sys; sys.path.insert(0,'.'); from train import *
s,i,p=load(sys.argv[1]); N,M=int(sys.argv[2]),int(sys.argv[3]); E=Engine(i,p); n=E.n; rng=np.random.default_rng(5); x=(rng.random((N,n,3))*E.cell.box).reshape(N,-1)*E.rs; tau=.01*E.rs**2; T=time.time()
for k in range(M//50):
    for _ in range(5): x,l,ac=E.sample(p,x,tau,10,int(rng.integers(2**62)),drift=0); tau*=np.exp(ac-.4)
    if k%4==3 or k==M//50-1:
        e=E.energy(p,x)[0]/n*1e6; m=np.median(e); w=10*np.median(abs(e-m)); print((k+1)*50,'E %.2f +- %.2f med %.2f kept %.2f off %d low %d lnpsi %.1f acc %.2f t %.0f'%(e.mean(),e.std()/N**.5,m,e[abs(e-m)<w].mean(),(abs(e-m)>=w).sum(),(e<m-w).sum(),l.mean(),ac,time.time()-T),flush=True)
np.savez(sys.argv[1].replace('.npz','.rand.npz'),x=x,tau=tau)
