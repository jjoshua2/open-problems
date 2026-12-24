import sys,time,numpy as np,pbf,fast,hubbf as H
st,d=pbf.load(sys.argv[1]); L=st.geo.L; R=fast.Resp(st,(.4,),1); per=int(sys.argv[2]); x=d['x'][np.arange(128)%len(d['x'])].copy(); r=H.seeds(128,int(sys.argv[3])); s=float(sys.argv[4]) if len(sys.argv)>4 else 1; c0=float(d['c0'])
R.run(d['coef']*s,c0,x,r,burn=25,eloc=False); t=time.time(); oe=R.run(d['coef']*s,c0,x,r,ns=per,thin=2)[1]; e=oe/L; print(sys.argv[1:],f'{e.mean():.5f} +- {e.mean(0).std(ddof=1)/128**.5:.5f} naive {e.std()/e.size**.5:.5f}',round(time.time()-t),flush=True)
