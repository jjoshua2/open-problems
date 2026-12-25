"""energy of a carried state for a few factors on its response, same start: facm.py run.npz lam lx,ly,n seed per factors..."""
import sys,time,numpy as np,cells as J,resplib as Q,hubbf as H
run,lam,cell,seed,per,fs=sys.argv[1],int(sys.argv[2]),tuple(map(int,sys.argv[3].split(","))),int(sys.argv[4]),int(sys.argv[5]),[float(v) for v in sys.argv[6:]]
c=J.Cell(J.Ref(lam),*cell); st=J.build(c,run); L=c.L; nc=64; x0=H.random_conf(st.geo.lat,nc,*st.N,seed); r=H.seeds(nc,seed); st.run(x0,r,seeded=False,burn=200,single=True,eloc=False)
if "cs" in np.load(run).files: co,c0=J.coefs(run)
mu=0
if fs!=[0]: import loc; R=loc.Resp(st,(.4,),1); y=np.concatenate([st.run(x0,r,ns=8,thin=3,single=True,eloc=False)[0].reshape(-1,L)]); F,*_=R.feat(y,h=False); g=F@co; mu=g.mean(); print("c0 of the run",c0,"mean response here",mu,"spread",g.std())
print(cell,"gap",round(c.gap,4),flush=True)
for f in fs:
    t=time.time(); x=x0.copy()
    if f==0: _,oe,*_=st.run(x,r,ns=per,thin=3,single=True)
    else: _,oe,_,i=Q.Resp(st).run(f*co,1-f*mu,x,r,burn=40,ns=per,thin=3)
    oe=np.asarray(oe).reshape(per,nc)/L; print("factor",f,"E",round(oe.mean(),6),"+-",round(oe.mean(0).std(ddof=1)/nc**.5,6),"var",round(oe.var()*L,3),round(time.time()-t),"s",flush=True)
