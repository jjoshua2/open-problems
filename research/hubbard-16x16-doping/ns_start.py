"""start without stripes on any cell: ns_start.py tables.npz out.npz lx ly nel lam U field:reg chains samples"""
import sys, time, numpy as np, cbf, ppf, partial, pstart, meanfield as mf, hubbf as H
a=sys.argv; src,_=cbf.load(a[1]); lx,ly,N,lam=map(int,a[3:7]); U=float(a[7]); f,reg=map(float,a[8].split(":")); nc,ns=int(a[9]),int(a[10])
G=cbf.Geo(lx,ly,lam,0,src.geo.rb); b,k=mf.tables(src,G); T={q:getattr(src,q) for q in ("f0","fm","hop","kap","ja")}
h,prof=partial.matrix(G,0,0.,0.,0.); st=cbf.State(G,N,np.linalg.eigh(h)[1][:,:N],b,U=U,prof=prof,**k,**T); st,inf=pstart.paired(st,h,"d",f,reg)
x=H.random_conf(G.lat,nc,N//2,N//2,5); r=H.seeds(nc,5); t=time.time(); st.run(x,r,burn=60,ns=0,eloc=False); _,oe,_,i=st.run(x,r,ns=ns,thin=2); e=oe.mean(0)/G.L
st.save(a[2],x=x,it=0); print(a[2:9],f"E {e.mean():.5f} +- {e.std(ddof=1)/nc**.5:.5f} var/L {oe.var()/G.L:.3f} gap {inf['gap']:.3f} unpaired {inf['unpaired']} acc {i[0]:.2f} drift {i[1]:.0e} {time.time()-t:.0f}s",flush=True)
