import sys,time; sys.path.insert(0,'.')
from train import *
s=dict(np.load(sys.argv[1],allow_pickle=True)); _,i,p=load(sys.argv[1]); E=Engine(i,p); x=s['x']; n,rs=E.n,E.rs; tau=2e-3*rs**2; t=time.time(); lim=float(sys.argv[2]); k=0
while time.time()-t<lim:
    x,l,ac=E.sample(p,x,tau,18,2*k); tau*=np.exp(ac-.6); x,l,a2=E.sample(p,x,tau/8,2,2*k+1,drift=0); k+=1
    if k%4==0:
        e=E.energy(p,x)[0]/n*1e6; print(k*20,'E %.1f +- %.1f med %.1f sd %.1f low %.0f lnpsi %.1f acc %.2f %.2f tau/rs2 %.5f t %.0f'%(e.mean(),e.std()/len(e)**.5,np.median(e),e.std(),e.min(),l.mean(),ac,a2,tau/rs**2,time.time()-t),flush=True)
s['x'],s['tau']=x,tau; np.savez(sys.argv[1],**s)
