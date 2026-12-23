"""energy of psi0 (1 + c.(f - mu)) sampled from itself, from random starts; resumable. usage: full.py coef.npz out chains blocks per thin burn seed"""
import sys,os,time,numpy as np,pbf,loc as resp,hubbf as H
z=np.load(sys.argv[1]); out=sys.argv[2]; nc,nb,per,thin,burn,seed=map(int,sys.argv[3:9]); st,_=pbf.load(str(z['state'])); R=resp.Resp(st,tuple(z['taus'])); c=z['coef']; c0=float(z['c0']); L=st.geo.L; f=out+'.npz'
if os.path.exists(f): d=dict(np.load(f)); x,r,E=d['x'],d['rng'],list(d['E'])
else:
    r=H.seeds(nc,seed); x=H.random_conf(st.geo.lat,nc,*st.N,seed); st.run(x,r,seeded=False,burn=200,single=True,eloc=False); t=time.time(); R.run(c,c0,x,r,burn=burn,ns=1,thin=0,eloc=False); print('warm-up',time.time()-t,flush=True); E=[]     # the anchor warms the chains, then the full state
while len(E)<nb*per:
    t=time.time(); _,oe,_,info=R.run(c,c0,x,r,ns=per,thin=thin); E+=list(oe); np.savez(out+'.tmp.npz',E=E,x=x,rng=r); os.replace(out+'.tmp.npz',f); e=np.array(E)/L; m=e.mean(0); n=len(e); W=e.var(0,ddof=1).mean() if n>1 else np.nan; se=m.std(ddof=1)/np.sqrt(nc); Rh=np.sqrt((n-1)/n+m.var(ddof=1)/W); print(f"n {e.size} E {e.mean():.6f} +- {se:.6f} var/L {e.var()*L:.4f} tau {se**2*e.size/e.var():.2f} Rhat {Rh:.4f} halves {e[:n//2].mean() if n>1 else 0:.5f} {e[n//2:].mean():.5f} acc {info[0]:.3f} {time.time()-t:.0f}s",flush=True)
