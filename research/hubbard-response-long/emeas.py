"""energy of states with a response, sampled from themselves: emeas.py chains per thin burn seed state..."""
import sys,time,numpy as np,pbf,fast,hubbf as H
nc,per,thin,burn,seed=map(int,sys.argv[1:6])
for f in sys.argv[6:]:
    st,d=pbf.load(f); R=fast.Resp(st,(.4,),1); L=st.geo.L; r=H.seeds(nc,seed); x=d['x'][np.arange(nc)%len(d['x'])].copy() if 'x' in d else H.random_conf(st.geo.lat,nc,*st.N,seed); t=time.time(); R.run(d['coef'],float(d['c0']),x,r,burn=burn,eloc=False,ns=1,thin=0); _,e,_,_=R.run32(d['coef'],float(d['c0']),x,r,ns=per,thin=thin); m=e.mean(0)/L; print(f'{f:24s} n {e.size} E {m.mean():.6f} +- {m.std(ddof=1)/nc**.5:.6f} var/L {e.var()/L:.4f} {time.time()-t:.0f}s',flush=True)
