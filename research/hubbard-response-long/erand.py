"""energy from random starts, resumable: erand.py state out chains blocks per thin burn seed"""
import sys,os,time,numpy as np,pbf,fast,hubbf as H
f,out=sys.argv[1:3]; nc,nb,per,thin,burn,seed=map(int,sys.argv[3:9]); st,d=pbf.load(f); R=fast.Resp(st,(.4,),1); L=st.geo.L; c,c0=d['coef'],float(d['c0']); ck=out+'.npz'
if os.path.exists(ck): z=dict(np.load(ck)); x,r,E,lp=z['x'],z['rng'],list(z['E']),list(z['l'])
else: r=H.seeds(nc,seed); x=H.random_conf(st.geo.lat,nc,*st.N,seed); st.run(x,r,seeded=False,burn=200,single=True,eloc=False); R.run(c,c0,x,r,burn=burn,ns=1,thin=0,eloc=False); E=[]; lp=[]
while len(E)<nb*per:
    t=time.time(); oc,e,l,info=R.run32(c,c0,x,r,ns=per,thin=thin); E+=list(e); lp+=list(l); np.savez(out+'.tmp.npz',E=E,l=lp,x=x,rng=r); os.replace(out+'.tmp.npz',ck); a=np.array(E)/L; m=a.mean(0); n=len(a); W=a.var(0,ddof=1).mean(); Rh=np.sqrt((n-1)/n+m.var(ddof=1)/W); se=m.std(ddof=1)/nc**.5; print(f"n {a.size} E {m.mean():.6f} +- {se:.6f} var/L {a.var()*L:.4f} tau {se**2*a.size/a.var():.2f} Rhat {Rh:.4f} halves {a[:n//2].mean():.5f} {a[n//2:].mean():.5f} {time.time()-t:.0f}s",flush=True)
