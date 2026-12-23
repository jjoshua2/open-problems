"""energy from random starts; resumable. usage: measure.py state(.npz|118|...:avg) out chains blocks per thin burn seed [single]"""
import sys,os,time,numpy as np,sbf
st,out,nc,nb,per,thin,burn,seed=sys.argv[1],sys.argv[2],*map(int,sys.argv[3:9]); 
if st=="118": s=sbf.load118(response=False)
elif st.endswith(":avg"): s,d=sbf.load(st[:-4]); s=sbf.State(s.geo,s.N,d["avg_F"],U=s.U,single=s.single,f_r=s.k["f_r"],**{q:d["avg_"+q] for q in sbf.KEYS if q!="f_r"})
else: s,_=sbf.load(st)
if len(sys.argv)>9: s.single=bool(int(sys.argv[9]))
f=out+".npz"
if os.path.exists(f): d=dict(np.load(f)); x,r,E=d["x"],d["rng"],list(d["E"])
else: x=sbf.random_conf(s.geo,nc,s.N,seed); r=sbf.seeds(nc,seed); s.run(x,r,burn=burn,eloc=False); E=[]
while len(E)<nb*per:
    _,oe,_,_=s.run(x,r,ns=per,thin=thin); E+=list(oe); np.savez(out+".tmp.npz",E=E,x=x,rng=r); os.replace(out+".tmp.npz",f); e=np.array(E)/s.geo.L; m=e.mean(0); n=len(e); W=e.var(0,ddof=1).mean(); R=np.sqrt((n-1)/n+m.var(ddof=1)/W); se=m.std(ddof=1)/np.sqrt(len(m)); print(f"{st} n {e.size} E {e.mean():.6f} +- {se:.6f} var/L {e.var()*s.geo.L:.4f} tau {(se**2*e.size/e.var()):.2f} Rhat {R:.4f} halves {e[:n//2].mean():.5f} {e[n//2:].mean():.5f}",flush=True)
