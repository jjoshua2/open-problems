"""own measurement from random starts, resumable: meas.py state.npz out seed samples_per_chain [burn]"""
import sys,os,time,numpy as np,pbf,fast,hubbf as H
st,d=pbf.load(sys.argv[1]); out=sys.argv[2]; seed=int(sys.argv[3]); T=int(sys.argv[4]); burn=int(sys.argv[5]) if len(sys.argv)>5 else 300; L=st.geo.L; nc=128; R=fast.Resp(st,(.4,),1); c,c0=d['coef'],float(d['c0']); ck=out+'.npz'
if os.path.exists(ck): z=np.load(ck); x,r,E,B=z['x'].copy(),z['r'].copy(),z['E'],int(z['B'])
else: x=H.random_conf(st.geo.lat,nc,*st.N,seed); r=H.seeds(nc,seed); E=np.zeros((0,nc)); B=0
def save(): np.savez(out+'.tmp.npz',x=x,r=r,E=E,B=B); os.replace(out+'.tmp.npz',ck)
t0=time.time()
while B<burn: R.run(c,c0,x,r,burn=20,ns=1,thin=0,eloc=False); B+=20; save()
print('burn-in done',round(time.time()-t0),flush=True)
while len(E)<T:
    e=R.run(c,c0,x,r,ns=16,thin=2)[1]/L; E=np.concatenate([E,e]); save(); m=E.mean(0); n=len(E); W=E.var(0,ddof=1).mean(); print(f'n {E.size} E {E.mean():.6f} +- {m.std(ddof=1)/np.sqrt(nc):.6f} naive {E.std()/np.sqrt(E.size):.6f} var/L {E.var()*L:.4f} Rhat {np.sqrt(((n-1)/n*W+m.var(ddof=1))/W):.5f} halves {E[:n//2].mean():.6f} {E[n//2:].mean():.6f} t {time.time()-t0:.0f}',flush=True)
