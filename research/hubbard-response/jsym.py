"""(sum over the shifts of the stripes) stochastic reconfiguration of the propagator state and its two-body response together. Resumable; keeps a running average."""
import argparse,os,time,numpy as np,scipy.linalg as sl,pbf,fast,sym,joint,lfit,hubbf as H
ap=argparse.ArgumentParser(); A=ap.add_argument; A("out"); A("--init"); A("--spec",default="ch=NM,pos=True"); A("--chains",type=int,default=128); A("--per",type=int,default=32); A("--thin",type=int,default=1); A("--burn",type=int,default=20); A("--steps",type=int,default=50); A("--lr",type=float,default=0.06); A("--shift",type=float,default=0.03); A("--eps",type=float,default=3e-3); A("--maxd",type=float,default=0.25); A("--seed",type=int,default=1); A("--ema",type=float,default=0.93); A("--save_min",type=float,default=3); a=ap.parse_args(); ck=a.out+".npz"; log=open(a.out+".log","a")
def say(*s): t=" ".join(map(str,s)); print(t,flush=True); log.write(t+"\n"); log.flush()
def store(path,st,c,c0,**k): st.save(path,coef=c,c0=c0,taus=[0.4],rmax=1,**k)
fresh=not os.path.exists(ck); st,d=pbf.load(a.init if fresh else ck); c,c0=d["coef"].copy(),float(d["c0"]); L=st.geo.L; nc=a.chains; cls,sc=pbf.tie(st.geo,freeze=("cn",),**joint.TIE); PA=cls["n"]; R=sym.Resp(st,(.4,),1)
lab,n6=lfit.groups(1,R.ncl,**eval(f"dict({a.spec})",vars(lfit))); lab=lab.reshape(R.ncl,6,128)[:,:3].ravel(); u,lab2=np.unique(lab,return_inverse=True); lab=lab2-(u[0]<0); K=lab.max()+1; idx=[np.flatnonzero(lab==k) for k in range(K)]; order=np.argsort(np.where(lab<0,K,lab),kind="stable"); cnt=np.array([len(i) for i in idx]); stt=np.r_[0,np.cumsum(cnt)[:-1]]; tot=cnt.sum(); red=lambda F: np.add.reduceat(F[:,order[:tot]],stt,axis=1)
if not fresh: x,r,it=d["x"],d["rng"],int(d["it"]); sa,da=pbf.load(a.out+"_avg.npz"); avg=[sa,da["coef"],float(da["c0"]),float(da["mass"])]
else: it=0; avg=None; r=H.seeds(nc,a.seed); x=d["x"][np.arange(nc)%len(d["x"])].copy(); R.srun(c,c0,x,r,burn=a.burn,eloc=False); say(vars(a),"parameters",PA,K)
def align(p,q): u,_,v=np.linalg.svd(p.T@q); return p@(u@v)
end=it+a.steps; last=time.time()
while it<end:
    t0=time.time(); oc,oe,ol,ow,info=R.srun(c,c0,x,r,ns=a.per,thin=a.thin); t1=time.time(); e=oe.ravel(); n=len(e); nb=len(R.map); W=ow.reshape(n,nb); X0=oc.reshape(n,L); O=0; G=0; ia=0; bad=0
    for b in range(nb):
        Y=np.empty_like(X0); Y[:,R.map[b]]=X0; Ob,F,av,_,bb=joint.grad(st,R,c,c0,Y,cls,sc); w=W[:,b]; O=O+Ob.astype(np.float64)*w[:,None]; q=w/av; G=G+red(F).astype(np.float64)*q[:,None]; ia=ia+q; bad+=bb
        if b==0: amed=np.median(np.abs(av))
    mu=G.mean(0)/ia.mean(); Oc=G-mu*ia[:,None]; X=np.hstack([O.astype(np.float64),Oc,ia[:,None]]); t2=time.time()
    med=np.median(e); s=1.4826*np.median(abs(e-med)); ec=np.clip(e,med-6*s,med+6*s); m0=np.median(X,0); lim=np.maximum(6*np.percentile(abs(X-m0),99,axis=0),12*X.std(0))+1e-12; X=np.clip(X,m0-lim,m0+lim); X-=X.mean(0); sd=X.std(0); keep=sd>1e-7; v=sd**2; vb=np.r_[np.full(PA,v[:PA].mean()),np.full(K,np.median(v[PA:PA+K])),v[-1]]; sd[~keep]=1; X/=sd; X[:,~keep]=0; pbf.lib.pthreads(4); S=X.T@X/n; f=X.T@(ec-ec.mean())/n; S[np.diag_indices(len(S))]+=a.shift+a.eps*vb/np.maximum(v,1e-14); dx=sl.solve(S,f,assume_a="pos"); q=np.sqrt(((X@dx)**2).mean()); h=a.lr*min(1,a.maxd/(a.lr*q)); dx=-h*dx/sd*keep
    st=st.updated(cls,dx[:PA]*sc); dc=dx[PA:PA+K]; c=c+np.append(dc,0)[lab]*(lab>=0); c0=c0+dx[-1]-mu@dc; z=1/amed; c*=z; c0*=z; R=sym.Resp(st,(.4,),1); it+=1
    if avg is None: avg=[st,c.copy(),c0,1.0]
    else: sa,ca,c0a,ms=avg; ms=min(ms+1,1/(1-a.ema)); w=1/ms; avg=[pbf.PState(st.geo,*st.N,[np.linalg.qr((1-w)*p+w*align(z_,p))[0] for p,z_ in zip(sa.Phi,st.Phi)],st.U,**{k:(1-w)*getattr(sa,k)+w*getattr(st,k) for k in st.KEYS}),(1-w)*ca+w*c,(1-w)*c0a+w*c0,ms]
    say(f"{it} E {e.mean()/L:.5f} +- {oe.mean(0).std(ddof=1)/np.sqrt(nc)/L:.5f} var {s*s/L:.4f}/{e.var()/L:.4f} |d| {q:.3f} max {abs(dx[:PA]*sc).max():.3f}/{abs(dc).max():.3f} acc {info[0]:.3f} drift {info[1]:.0e} bad {bad} t {t1-t0:.1f}+{t2-t1:.1f}+{time.time()-t2:.1f}")
    if time.time()-last>60*a.save_min or it==end: store(a.out+"_avg.npz",avg[0],avg[1],avg[2],mass=avg[3],x=x); store(ck,st,c,c0,x=x,rng=r,it=it); last=time.time()
