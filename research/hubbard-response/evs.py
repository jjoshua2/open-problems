"""own sampling of the shift sum: evs.py state.npz per_chain seed [out]; 128 chains"""
import sys,time,numpy as np,pbf,sym,hubbf as H
t=time.time(); st,d=pbf.load(sys.argv[1]); R=sym.Resp(st,(.4,),1); L=st.geo.L; c,c0=d['coef'],float(d['c0']); x=np.ascontiguousarray(d['x'][np.arange(128)%len(d['x'])]).copy(); r=H.seeds(128,int(sys.argv[3])); R.srun(c,c0,x,r,burn=20,eloc=False); E=[];W=[]
while sum(len(e) for e in E)<int(sys.argv[2]): _,e,_,w,_=R.srun(c,c0,x,r,ns=8,thin=1); E.append(e/L); W.append((w**2).sum(-1).mean())
E=np.concatenate(E); m=E.mean(0); print(sys.argv[1],f"{E.mean():.5f} +- {m.std(ddof=1)/128**.5:.5f} naive {E.std()/E.size**.5:.5f} var/L {E.var()*L:.4f} n {E.size} sum w^2 {np.mean(W):.2f} t {time.time()-t:.0f}",flush=True)
