"""stochastic reconfiguration for the stripe backflow state; resumable, saves every few minutes. The running average of the parameters is kept too."""
import argparse,os,time,numpy as np,scipy.linalg as sl,sbf
ap=argparse.ArgumentParser(); A=ap.add_argument; A("out"); A("--init",default="118"); A("--single",type=int,default=-1); A("--chains",type=int,default=256); A("--per",type=int,default=8); A("--thin",type=int,default=2); A("--burn",type=int,default=100); A("--steps",type=int,default=50); A("--lr",type=float,default=0.05); A("--shift",type=float,default=1e-2); A("--eps",type=float,default=1e-3); A("--maxd",type=float,default=0.2); A("--seed",type=int,default=1); A("--ema",type=float,default=0.9); A("--pex",type=float,default=0.25); a=ap.parse_args()
ck=a.out+".npz"; log=open(a.out+".log","a")
def say(*s): t=" ".join(map(str,s)); print(t,flush=True); log.write(t+"\n"); log.flush()
if os.path.exists(ck): s,d=sbf.load(ck); x,r,it=d["x"],d["rng"],int(d["it"]); avg={k[4:]:d[k] for k in d if k.startswith("avg_")}; mass=float(d["mass"])
else:
    s=sbf.load118(response=False) if a.init=="118" else sbf.load(a.init)[0]
    if a.single>=0: s.single=bool(a.single)
    x=sbf.random_conf(s.geo,a.chains,s.N,a.seed); r=sbf.seeds(a.chains,a.seed); t=time.time(); s.run(x,r,burn=a.burn,eloc=False); say("warm-up",round(time.time()-t)); it=0; avg=None; mass=1.0
L=s.geo.L; cls,nF=sbf.fclasses(s.geo); cnt=np.bincount(cls.ravel()); sc=np.r_[np.ones(2*(s.geo.nsh-1)+189),1/np.sqrt(cnt)]; end=it+a.steps; last=time.time(); say(vars(a),"parameters",len(sc))
def pack(s): return {**{q:s.k[q] for q in sbf.KEYS if q!="f_r"},"F":s.F()}
while it<end:
    t0=time.time(); oc,oe,ol,info=s.run(x,r,ns=a.per,thin=a.thin,pex=a.pex); t1=time.time(); e=oe.ravel(); n=len(e); med=np.median(e); w=1.4826*np.median(abs(e-med)); ec=np.clip(e,med-6*w,med+6*w); O,_=s.grad(oc.reshape(n,-1),cls); O=O.astype(np.float64)*sc; t2=time.time()
    lim=np.percentile(abs(O-np.median(O,0)),99.8,axis=0)*3+1e-12; m0=np.median(O,0); O=np.clip(O,m0-lim,m0+lim); O-=O.mean(0); S=O.T@O/n; f=O.T@(ec-ec.mean())/n; dg=np.diag(S).copy(); S[np.diag_indices(len(S))]+=a.shift*dg+a.eps*dg.mean()*0+1e-10; dx=sl.solve(S,f,assume_a="pos"); q=np.sqrt(((O@dx)**2).mean()); st=a.lr*min(1,a.maxd/(a.lr*q)); s=sbf.updated(s,-st*dx*sc,cls); F=s.ref; it+=1
    p=pack(s)
    if avg is None: avg=p; mass=1.0
    else: mass=min(mass+1,1/(1-a.ema)); avg={k:avg[k]+(p[k]-avg[k])/mass for k in p}
    say(f"{it} E {e.mean()/L:.5f} +- {oe.mean(0).std(ddof=1)/np.sqrt(oe.shape[1])/L:.5f} var {w*w/L:.4f}/{e.var()/L:.4f} |d| {q:.3f} acc {info[0]:.3f} t {t1-t0:.1f}+{t2-t1:.1f}+{time.time()-t2:.1f}")
    if time.time()-last>240 or it==end: sbf.save(s,ck,x=x,rng=r,it=it,mass=mass,**{"avg_"+k:v for k,v in avg.items()}); last=time.time()
