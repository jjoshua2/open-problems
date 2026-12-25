# settle.py C.npz SECONDS WALKERS: samples of the state's own distribution
import sys; sys.path.insert(0,'/home/claude/rounds/qmbl-gas-rounds-spin/train')
from train import *
f,sec,N=sys.argv[1],float(sys.argv[2]),int(sys.argv[3]); s,inst,p=load(f); E=Engine(inst,p); n=E.n; x=np.resize(s['x'],(N,s['x'].shape[1])); tau=float(s['tau']); t=time.time(); k=0
while time.time()-t<sec:
    x,l,ac=E.sample(p,x,tau,10,k,drift=0 if k<5 else 1); k+=1; tau*=np.exp(ac-.6)
    if k%5==0: e=E.energy(p,x)[0]/n*1e6; print(k,'E %.1f +- %.1f median %.1f acc %.2f tau %.3f t %.0f'%(e.mean(),e.std()/N**.5,np.median(e),ac,tau,time.time()-t),flush=True)
s|=dict(x=x,tau=tau); np.savez(f,**s)
